"""Manual curation for individually identified candidate sequences."""

from contextlib import ExitStack
import csv
from dataclasses import asdict
import json
import os
from pathlib import Path

from . import recombination
from .acquisition import require
from .align import Comparator
from .candidate_quality import CandidateQualityGate, exclude_references
from .candidate_state import empty_review, load_candidate, open_holds, sha
from .classify import References
from .config import locked, save_json
from .core import accession, atomic_bytes, inventory, read_ictv, records, validate_orf1, write_tsv
from .metadata import accession_filename, annotation, prior
from .policy import CurationPolicy
from .reference_check import check_references
from .registry import Entry, encode, parse, refresh_json


def run_screen(cases, sequences, baseline, comparator, output):
    results = {k: dict(status="incomplete", species=sorted(labels)) for k, labels in cases.items()}
    names = {"signal_mosaique": "signal", "aucun_signal_detecte": "no_signal", "analyse_incomplete": "incomplete"}
    try:
        folder = os.environ.get("SCANELLOME_3SEQ_DIR")
        tools = recombination.ScreenTools.check(
            "mafft", Path(folder) / "3seq" if folder else "3seq",
            Path(folder) / "ptable" if folder else None,
        )
        method = recombination.screen_cases(cases, sequences, baseline, comparator, tools, output)
        with (output / "recombination.tsv").open(newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        require(sorted(r["accession"] for r in rows) == sorted(cases), "Incomplete 3SEQ report")
        for row in rows:
            acc = row["accession"]
            result = results[acc]
            result.update(tool="3SEQ", version=next((line.strip() for line in tools.versions["3seq"].splitlines() if "Version " in line), "unknown"),
                          ptable_sha256=tools.versions["ptable_sha256"], batch_size=len(cases),
                          alpha_panel=method["alpha_panel"])
            for key in ("signal_scope", "triplets_tested", "triplets_skipped", "p_adjusted_screen"):
                result[key] = {"sous_limite_numerique": "underflow", "inter_especes": "between_species",
                               "intra_espece": "within_species"}.get(row[key], row[key])
            result["status"] = names[row["status"]] if row["triplets_skipped"] == "0" else "incomplete"
    except Exception as exc:
        (output / "3seq-error.log").write_text(str(exc) + "\n")
        print("3SEQ unavailable or incomplete. Held records remain under review.", flush=True)
    return results


def _report(output, results):
    fields = ["accession", "review_id", "status", "matching_species", "p_adjusted_screen", "triplets_skipped"]
    write_tsv(output / "3seq-review.tsv", fields, [
        (acc, sha((acc + "\0" + item["sequence_sha256"]).encode()), item["status"],
         ";".join(item["species"]), item.get("p_adjusted_screen", ""), item.get("triplets_skipped", ""))
        for acc, item in sorted(results.items())])
    if any(item["status"] == "incomplete" for item in results.values()):
        print("3SEQ incomplete. Use rescreen on the saved ORF1 before release.", flush=True)


def screen_new(run, passing, raw, baseline, comparator, ledger):
    cases = recombination.cases_from_run(run)
    holds = {accession(k) for g, k, status, reason in ledger if status == "review" and reason == "multiple_species"}
    require(set(cases) == holds, "Mismatch between multiple assignments and held records")
    if not cases:
        return False
    sequences = {a: s for a, s, g, key in passing if a in cases}
    hosts = {a: raw["files"][g]["hosts"][key] for a, s, g, key in passing if a in cases}
    results = run_screen(cases, sequences, baseline, comparator, run / "reports")
    for acc, result in results.items():
        result.update(host=hosts[acc], sequence_sha256=sha(sequences[acc].encode()))
    save_json(run / "reports/held_orf1.json", results)
    _report(run / "reports", results)
    return {a: result["status"] for a, result in results.items()}


def _release_references(repo, output):
    policy = CurationPolicy.load(repo.curation)
    refs = References(repo.src)
    hidden = set(policy.rules)
    for other in (repo.root / "candidates").glob("*/review.json"):
        hidden.update(a for a, _ in open_holds(json.loads(other.read_bytes())))
    exclude_references(refs, hidden)
    check_references(refs, output, skip_invalid=True, allow_empty=True)
    return refs, policy


def _release(repo, genus, acc, seq, target, result, refs, policy, gate=None):
    require(result["status"] in {"signal", "no_signal"}, "Complete 3SEQ before release")
    require(target in result["species"] and refs.species_genus.get(target) == genus,
            "Choose a matching species from the current genus")
    validate_orf1(seq, acc)
    require(not policy.quality(seq), "The held ORF1 fails quality checks")
    host = result["host"]
    filename = accession_filename(repo, acc, host)
    require(filename, "Host has no verified database code")
    folder = refs.species_path[target]
    history = repo.root / "candidates" / genus / "representatives.fasta"
    _, _, metadata = prior(repo, genus, history)
    _, issue = annotation(dict(genus=genus, species=target, database=folder.parent.name,
                               accession=acc, host=host), metadata, read_ictv(repo.src))
    require(not issue, "Cannot validate release metadata: " + str(issue))
    quality = (gate or CandidateQualityGate(refs, policy.rules)).evaluate(acc, seq, target)
    require(quality.accepted, "ORF1 quality review required: " + quality.status)
    path = folder / filename
    require(not os.path.lexists(path) and path.parent.resolve() == folder, "Individual FASTA path conflict")
    return path


def _case(repo, genus, request, bundle, review, entries, output, threads):
    action, key = request["action"], request["review_id"]
    target = request.get("species", "")
    row = review["records"].get(key)
    require(row and row["status"] == "open" and "orf1" in row["kinds"] and "recombination" in row,
            "Choose the ORF1 review ID of an open multiple assignment")
    acc, result = row["accession"], row["recombination"]
    require(result["sequence_sha256"] == row["sequence_sha256"], "The screened ORF1 changed")
    require(acc in entries and entries[acc].status == "review" and not entries[acc].in_database
            and entries[acc].reason == "multiple_species" and acc not in inventory(repo.src)[1],
            "Accession is no longer held for multiple assignments")
    siblings = [r for r in review["records"].values() if r["accession"] == acc and r["status"] == "open"]
    require(all(r["reasons"] == ["multiple_species"] and (r is row or "orf1" not in r["kinds"])
                for r in siblings), "Resolve competing holds first")
    seq = records(bundle["files"][row["sequence_file"]].decode())[0][1]
    require(action == "release" or not target, "Only a release accepts a target species")
    if action in {"release", "rescreen"}:
        refs, policy = _release_references(repo, output)
        if action == "rescreen":
            comparator = Comparator(threads=threads)
            try:
                current = run_screen({acc: result["species"]}, {acc: seq},
                                     recombination.reference_snapshot(refs), comparator, output)[acc]
            finally:
                comparator.close()
            current.update(sequence_sha256=row["sequence_sha256"], host=result["host"])
            row.setdefault("prior_screens", []).append(result)
            row["recombination"] = current
            _report(output, {acc: current})
            return
        path = _release(repo, genus, acc, seq, target, result, refs, policy)
        with path.open("xb") as stream:
            stream.write(f">{acc}\n{seq}\n".encode("ascii"))
        entries[acc] = Entry("integrated", "manual_release", True, True, "candidate_review")
    else:
        require(action == "exclude", "Unknown review decision")
        entries[acc] = Entry("excluded", "manual_exclusion", False, False, "candidate_review")
    for item in siblings:
        item.update(status="validated" if action == "release" else "rejected", resolution=request)


def decide(repo, genus, request, output, threads, *, changes=None):
    with ExitStack() as local, locked(repo.src):
        bundle = load_candidate(repo, genus)
        if bundle is None:
            require(request["action"] == "withdraw" and "expected_state_sha256" not in request,
                    "Build the candidate before reviewing it")
            review = empty_review(genus)
        else:
            require(request.get("expected_state_sha256", bundle["state_sha256"]) == bundle["state_sha256"],
                    "Candidate changed. Reload the candidate tree.")
            review = json.loads(bundle["files"]["review.json"])
        require(request.get("request_id") is None or all(old.get("request_id") != request["request_id"]
                for old in review.get("decisions", [])), "This request was already applied")
        entries = parse(repo.history.read_bytes())
        action = request["action"]
        require("monitor" not in request or action in {"accept_review", "release"} and request["monitor"] is True,
                "Monitoring requires an explicit validation")
        if action in {"correct_orf1", "exclude", "accept_review", "review_batch"}:
            from .review_recheck import normalized_bundle
            bundle = normalized_bundle(bundle, entries)
            review = json.loads(bundle["files"]["review.json"])
        bulk = "review_ids" in request
        row = {} if bulk or action == "correct_orf1" else review["records"].get(request.get("review_id"), {})
        if action == "review_batch":
            from .review_batch import select_batch
            from .review_validation import apply_selection
            apply_selection(repo, bundle, review, entries, select_batch(request, bundle, review),
                            output=output, threads=threads, changes=changes if changes is not None else local)
        elif action in {"recheck", "accept_review"}:
            from .review_recheck import decide_checked
            decide_checked(repo, genus, request, bundle, review, entries, output, threads,
                           changes if changes is not None else local)
        elif action == "correct_orf1":
            from .review_edit import correct
            request = correct(repo, genus, request, bundle, review, entries, output, threads,
                              changes if changes is not None else local)
        elif action == "revise_start":
            from .start_revision import queue_start
            queue_start(repo, genus, request, bundle, review, entries)
        elif bulk or (action == "exclude" and "recombination" not in row and row.get("reasons") != ["no_hit"]):
            from .review_removal import exclude
            exclude(repo, genus, request, bundle, review, entries, changes if changes is not None else local)
        elif action in {"withdraw", "restore"}:
            from .start_revision import guard_revisions
            (changes if changes is not None else local).enter_context(guard_revisions(repo, [genus], []))
            _withdraw(repo, genus, request, bundle, review, entries)
        elif row.get("reasons") == ["no_hit"]:
            from .no_hit_review import resolve
            resolve(repo, genus, request, bundle, review, entries, changes if changes is not None else local)
        else:
            _case(repo, genus, request, bundle, review, entries, output, threads)
        if action == "release" and request.get("monitor"):
            from .review_monitor import register_monitor
            species = request["species"]
            if row["reasons"] == ["no_hit"]:
                from .no_hit_review import split_target
                species = split_target(genus, species)[1]
            register_monitor(review, request["review_id"], species, bundle["files"])
        if action != "rescreen":
            atomic_bytes(repo.history, encode(entries))
            refresh_json(repo.src)
        review.setdefault("decisions", []).append(request)
        return review


def verify_decision(repo, genus, request):
    bundle = load_candidate(repo, genus)
    review = json.loads(bundle["files"]["review.json"])
    members = json.loads(bundle["files"]["members.json"])
    action = request["action"]
    if action == "correct_orf1":
        from .review_edit import verify_correction
        return verify_correction(bundle, request, review, members)
    if action in {"accept_review", "review_batch"}:
        from .review_validation import verify_selection
        return verify_selection(bundle, request, review, members)
    if action == "revise_start":
        from .start_revision import requested_starts
        selected = requested_starts(request)
        keys = list(selected)
        revisions = review.get("start_revisions", {})
        pending = {acc: history[-1] for acc, history in revisions.items()
                   if history and history[-1]["request_id"] == request["request_id"]}
        require(review.get("decisions", [])[-1:] == [request] and pending.keys() == selected.keys(),
                "Missing ORF1 start decision")
        for acc, row in selected.items():
            require(pending[acc]["status"] == "pending" and pending[acc]["start_nt"] == row["start_nt"]
                    and pending[acc]["original_sha256"] == row["sequence_sha256"]
                    and members.get(acc, {}).get("status") == "excluded",
                    "Incomplete ORF1 start revision for " + acc)
    elif action == "recheck":
        require(review.get("decisions", [])[-1:] == [request], "Review decision missing")
        selected = [review["records"][k] for k in request["review_ids"]]
        require(all(row["status"] == "open" for row in selected), "Review status mismatch")
        keys = [row["accession"] for row in selected]
    elif "review_ids" in request:
        require(review.get("decisions", [])[-1:] == [request], "Missing exclusion decision")
        keys = []
        for key in request["review_ids"]:
            row = review["records"].get(key, {})
            decision = row.get("resolution", {})
            require(row.get("status") == "rejected" and decision.get("request_id") == request["request_id"]
                    and decision.get("review_id") == key, "The selected exclusions were not recorded together")
            keys.append(row["accession"])
    else:
        keys = request.get("accessions") or [review["records"][request["review_id"]]["accession"]]
    eligible = action in {"release", "restore"}
    if action == "release" and request.get("monitor"):
        require(keys[0] in review.get("monitored", {}), "Monitoring could not be saved")
    if action == "release" and review["records"][request["review_id"]]["reasons"] == ["no_hit"]:
        from .no_hit_review import verify_assignment
        verify_assignment(genus, bundle, request, review["records"][request["review_id"]])
    for acc in keys:
        require((members.get(acc, {}).get("status") == "eligible") == eligible, "Unexpected candidate status for " + acc)
    for name in ("all_sequences.fasta", "representatives.fasta"):
        if not eligible or name == "all_sequences.fasta":
            exported = {accession(h) for h, _ in records(bundle["files"][name].decode())}
            if action == "restore" and set(keys) - exported:
                exported.update(_restored_omissions(bundle["files"], members, review))
            for acc in keys:
                require((acc in exported) == eligible, "Candidate export inconsistent for " + acc)


def _restored_omissions(files, members, review):
    """A monitored representative may still be ineligible for the tree."""
    representatives = {accession(h): sha(s.encode()) for h, s in records(files["representatives.fasta"].decode())}
    for omission in json.loads(files["tree_snapshot.json"])["omitted_records"]:
        acc = omission["accession"]
        watch = review.get("monitored", {}).get(acc)
        if not watch or acc in review.get("withdrawn", {}):
            continue
        row = review["records"][watch["review_id"]]
        member = members.get(acc, {})
        if (row["accession"] == acc and row["status"] == "validated" and "orf1" in row["kinds"]
                and member.get("status") == "eligible" and member.get("representative") == acc
                and row["reasons"] == ["candidate_tree:" + omission["reason"]]
                and watch["sequence_sha256"] == row["sequence_sha256"]
                == member["sequence_sha256"] == representatives.get(acc)):
            yield acc


def _withdrawal_source(source):
    return source if "candidate_review" in source.split("|") else source + "|candidate_review"


def _withdraw(repo, genus, request, bundle, review, entries):
    keys = request["accessions"]
    require(isinstance(keys, list) and 0 < len(keys) <= 500 and
            all(isinstance(k, str) and accession(k) == k for k in keys) and len(set(keys)) == len(keys),
            "Choose distinct individual accessions")
    withdrawn = review.setdefault("withdrawn", {})
    published = prior(repo, genus)[1]
    members = json.loads(bundle["files"]["members.json"]) if bundle else {}
    snapshot = {accession(h): (h, s) for h, s in records(bundle["files"]["all_sequences.fasta"].decode())} if bundle else published
    reps = {accession(h) for h, _ in records(bundle["files"]["representatives.fasta"].decode())} if bundle else set(published)
    if bundle and review.get("monitored"):
        for header, seq in records(bundle["files"]["representatives.fasta"].decode()):
            key = accession(header)
            if key in review["monitored"]:
                snapshot.setdefault(key, (header, seq))
    sources, paths = {}, {}
    for path in repo.src.glob("db_" + genus + "*/*/*.fasta"):
        if path.name.split(".")[0] in keys:
            require(not any(p.is_symlink() for p in (path, path.parent, path.parent.parent)), "Symlinked reference")
            (header, seq), = records(path.read_text())
            key = accession(header)
            require(key not in sources and key == path.name.split(".")[0], "Ambiguous source record")
            sources[key] = sha(seq.encode())
            paths[key] = path
    for acc in keys:
        entry = entries.get(acc)
        require(entry and entry.in_database and acc in sources, "Missing individual sequence for " + acc)
        if request["action"] == "withdraw":
            require(entry.status == "integrated" and acc not in withdrawn and acc in snapshot and
                    (not bundle or members.get(acc, {}).get("status") == "eligible") and
                    sources[acc] == sha(snapshot[acc][1].encode()), "Only current unchanged candidate sequences can be withdrawn")
            reason = request.get("reason", "manual_withdrawal")
            require(reason in {"manual_withdrawal", "suspected_recombinant"}, "Invalid withdrawal reason")
            withdrawn[acc] = dict(actor=request["actor"], reason=reason, sequence_sha256=sources[acc],
                                  previous=asdict(entry), header=snapshot[acc][0] if acc in reps else None)
            if acc in review.get("monitored", {}):
                from .review_monitor import clear_monitor
                withdrawn[acc]["monitor"] = review["monitored"][acc]
                clear_monitor(review, acc)
            entries[acc] = Entry("excluded", reason, True, entry.in_history, _withdrawal_source(entry.source))
        else:
            saved = withdrawn.get(acc)
            previous_source = saved["previous"]["source"] if saved else ""
            # Older withdrawals always appended the review source, including on previously reviewed records.
            require(saved and saved["sequence_sha256"] == sources[acc] and entry.status == "excluded" and
                    entry.reason == saved["reason"] and entry.source in
                    (_withdrawal_source(previous_source), previous_source + "|candidate_review"),
                    "Only an unchanged manual withdrawal can be restored")
            original = Entry(**saved["previous"])
            require(original.status == "integrated" and original.in_database, "Invalid prior registry status")
            entries[acc] = original
            if "monitor" in saved:
                review.setdefault("monitored", {})[acc] = saved["monitor"]
            del withdrawn[acc]
    return paths


def published_members(repo, genus, path, version):
    """Identify unchanged source records when withdrawing from a published baseline."""
    import hashlib
    from .candidate_actions import git
    from .visualization.collect import read_genus

    if not repo.revision():
        return set()
    name = path.relative_to(repo.root).as_posix()
    ref = git(repo.root, "log", "-1", "--format=%H", "--", name).decode().strip()
    if not ref or git(repo.root, "show", ref + ":" + name) != path.read_bytes():
        raise ValueError("Expected a committed published baseline")
    _, tips, _ = read_genus(repo.root, genus, version)
    unchanged = set()
    for record in git(repo.root, "ls-tree", "-r", "-z", ref, "--", "src").split(b"\0"):
        if not record:
            continue
        meta, name = record.split(b"\t", 1)
        candidate = Path(name.decode())
        if len(candidate.parts) != 4 or not candidate.parts[1].startswith("db_" + genus) or candidate.suffix != ".fasta":
            continue
        acc = candidate.name.split(".")[0]
        source = repo.root / candidate
        if acc not in tips or not source.is_file() or source.is_symlink():
            continue
        raw = source.read_bytes()
        oid = hashlib.sha1(b"blob %d\0" % len(raw) + raw).hexdigest()
        if meta.split()[-1].decode() == oid:
            unchanged.add(acc)
    return unchanged
