"""Re-annotate an existing candidate ORF1 without fetching it again."""

from contextlib import contextmanager
import json
from pathlib import Path
import re
import tempfile

from .acquisition import require
from .candidate_state import load_candidate, observe_review, open_holds, sha
from .config import locked
from .core import accession, atomic_bytes, read_fasta, records, validate_orf1, write_tsv
from .metadata import fields
from .registry import Entry, encode, parse, refresh_json


def trimmed(sequence, start, acc):
    require(type(start) is int and 1 < start <= len(sequence) and (start - 1) % 3 == 0,
            "Select a later in-frame codon in this ORF1")
    result = sequence[start - 1:]
    validate_orf1(result, acc)
    return result


def source_file(repo, genus, acc):
    paths = [p for p in repo.src.glob(f"db_{genus}*/*/*.fasta") if p.name.split(".")[0] == acc]
    require(len(paths) == 1, "Expected one individual record for " + acc)
    path = paths[0]
    require(not any(p.is_symlink() for p in (path, *path.parents)), "Symlinked individual record")
    (header, sequence), = read_fasta(path)
    require(accession(header) == acc, "Individual accession mismatch")
    return path, header, sequence


def requested_starts(request):
    """Normalize the original single-tip form and the explicit multi-tip form."""
    common = {"schema", "genus", "request_id", "expected_state_sha256", "action", "actor", "origin", "run_id"}
    if "revisions" in request:
        require(request.keys() - common == {"revisions"}, "Do not mix start request formats")
        rows = request["revisions"]
    else:
        keys = request.get("accessions")
        require(request.keys() - common == {"accessions", "start_nt", "sequence_sha256"}
                and isinstance(keys, list) and len(keys) == 1, "Invalid start revision request")
        rows = [dict(accession=keys[0], start_nt=request["start_nt"], sequence_sha256=request["sequence_sha256"])]
    require(request.get("action") == "revise_start" and isinstance(rows, list) and 1 <= len(rows) <= 100,
            "Choose 1 to 100 ORF1 start revisions")
    selected = {}
    for row in rows:
        require(isinstance(row, dict) and set(row) == {"accession", "start_nt", "sequence_sha256"}
                and isinstance(row["accession"], str) and accession(row["accession"]) == row["accession"]
                and type(row["start_nt"]) is int and row["start_nt"] > 1 and (row["start_nt"] - 1) % 3 == 0
                and isinstance(row["sequence_sha256"], str) and re.fullmatch("[0-9a-f]{64}", row["sequence_sha256"]),
                "Invalid ORF1 start revision")
        require(row["accession"] not in selected, "Choose each accession only once")
        selected[row["accession"]] = row
    return selected


def queue_start(repo, genus, request, bundle, review, entries):
    from .candidate_review import _withdraw

    selected = requested_starts(request)
    require(request.get("expected_state_sha256") == bundle["state_sha256"]
            and request.get("genus", genus) == genus and request.get("request_id") and request.get("actor"),
            "Invalid start revision request")
    members = json.loads(bundle["files"]["members.json"])
    targets = {}
    for header, seq in records(bundle["files"]["all_sequences.fasta"].decode()):
        acc = accession(header)
        if acc not in selected:
            continue
        row = selected[acc]
        require(sha(seq.encode()) == row["sequence_sha256"] == members.get(acc, {}).get("sequence_sha256"),
                "Stale ORF1 sequence for " + acc)
        history = review.get("start_revisions", {}).get(acc, [])
        require(not history or history[-1]["status"] == "accepted", "Unresolved prior start revision")
        targets[acc] = (header, sha(trimmed(seq, row["start_nt"], acc).encode()))
    require(targets.keys() == selected.keys(), "Choose current candidate sequences")
    # Check all sources against the same snapshot before writing the ledger.
    paths = _withdraw(repo, genus, dict(action="withdraw", accessions=list(selected), actor=request["actor"]),
                      bundle, review, entries)
    for acc, row in selected.items():
        require(not any(p.is_symlink() for p in paths[acc].parents), "Symlinked individual record")
        prior = review["withdrawn"].pop(acc)
        header, revised = targets[acc]
        peers = {key: item["sequence_sha256"] for key, item in members.items()
                 if key not in selected and item.get("representative") == acc and item.get("status") == "eligible"}
        history = review.setdefault("start_revisions", {}).setdefault(acc, [])
        history.append(dict(status="pending", request_id=request["request_id"], actor=request["actor"],
                            was_representative=prior["header"] is not None, cluster_members=peers,
                            start_nt=row["start_nt"], original_sha256=prior["sequence_sha256"],
                            revised_sha256=revised, path=paths[acc].relative_to(repo.root).as_posix(),
                            header=header, previous=prior["previous"]))
        entries[acc] = Entry("excluded", "start_revision_pending", True, entries[acc].in_history, entries[acc].source)


def pending_links(review):
    links = {}
    for leader, history in review.get("start_revisions", {}).items():
        edit = history[-1]
        if edit["status"] != "pending" or not edit.get("was_representative"):
            continue
        for key, digest in edit["cluster_members"].items():
            require(key != leader and key not in links, "Overlapping pending representative revisions")
            links[key] = (leader, digest)
    return links


def archive_starts(repo, genus, review, sequences):
    decision = (review.get("decisions") or [{}])[-1]
    for acc, history in review.get("start_revisions", {}).items():
        item = history[-1]
        if item["status"] != "pending":
            continue
        _, _, seq = source_file(repo, genus, acc)
        require(sha(seq.encode()) == item["original_sha256"], "Pending ORF1 source changed")
        key = observe_review(review, sequences, accession=acc, sequence=seq, header=item["header"],
                             origin=item["request_id"], reasons=["start_revision_original"])
        original = review["records"][key]
        original["status"] = "superseded"
        if decision.get("action") == "revise_start" and decision.get("request_id") == item["request_id"]:
            original.setdefault("resolution", dict(action="revise_start", request_id=item["request_id"]))


def compatible_revision(review, acc, published, protected, entry):
    if not entry or not entry.in_database:
        return False
    seq = published[1]
    matched = False
    for item in review.get("start_revisions", {}).get(acc, []):
        if item["original_sha256"] != sha(seq.encode()):
            continue
        if item["status"] == "review":
            return entry.status == "review" and entry.reason == "start_revision_review" and not protected
        if item["status"] != "accepted":
            return False
        seq = trimmed(seq, item["start_nt"], acc)
        if sha(seq.encode()) != item["revised_sha256"]:
            return False
        matched = True
    if not matched or entry.status != "integrated":
        return False
    if not protected:
        return True
    left, right = fields(protected[0]), fields(published[0])
    return seq == protected[1] and all(left[k] == right[k] for k in left if k != "GENOTYPE")


def revision_hold(review, row, status):
    history = review.get("start_revisions", {}).get(row["accession"])
    return (history and history[-1]["status"] == "review" and status and status.status == "review"
            and row["sequence_sha256"] == history[-1]["revised_sha256"])


@contextmanager
def guard_revisions(repo, genera, paths):
    """Roll back a local revision if candidate assembly fails before commit."""
    from .candidate_state import install_candidate, recover_candidates

    before = {g: load_candidate(repo, g) for g in genera}
    originals = {p: p.read_bytes() if p.exists() else None
                 for p in [*paths, repo.history, repo.src / "accessions.json"]}
    try:
        yield
    except BaseException:
        with locked(repo.src):
            for path, data in originals.items():
                if data is None:
                    path.unlink(missing_ok=True)
                elif not path.exists() or path.read_bytes() != data:
                    atomic_bytes(path, data)
            recover_candidates(repo)
            for genus, saved in before.items():
                current = load_candidate(repo, genus)
                if saved and current and current["state_sha256"] != saved["state_sha256"]:
                    install_candidate(repo, genus, saved["files"], expected_state_hash=current["state_sha256"])
        raise


def apply_pending(repo, selected, observations, output, threads, changes):
    from .align import Comparator
    from .candidate_quality import CandidateQualityGate, exclude_references
    from .classify import References
    from .core import read_ictv
    from .pipeline import classify_batch, reference_flags
    from .policy import CurationPolicy
    from .reference_check import check_references

    reviews, pending, baselines, hidden = {}, {}, {}, set()
    for path in (repo.root / "candidates").glob("*/review.json"):
        genus = path.parent.name
        review = json.loads(path.read_bytes())
        hidden.update(a for a, _ in open_holds(review))
        if (path.parent / "representatives.fasta").is_file():
            baselines[genus] = path.parent / "representatives.fasta"
        if genus not in selected:
            continue
        for acc, history in review.get("start_revisions", {}).items():
            if history[-1]["status"] == "pending":
                require(acc not in pending, "Duplicate start revision")
                pending[acc] = (genus, history[-1])
                reviews[genus] = review
    if not pending:
        return {}
    from .start_alerts import known_starts
    exceptions = known_starts(repo.root)
    work = output / "start-revisions"
    work.mkdir(exist_ok=True)
    with locked(repo.src):
        for genus, review in reviews.items():
            require(review == json.loads(load_candidate(repo, genus)["files"]["review.json"]),
                    "Start revision changed during processing")
        policy = CurationPolicy.load(repo.curation)
        entries = parse(repo.history.read_bytes())
        hidden.update(policy.rules)
        refs = References(repo.src)
        exclude_references(refs, hidden)
        check_references(refs, work, skip_invalid=True, allow_empty=True)
        raw = dict(genera=[], files={}, searches={})
        paths, headers, revised, passing, decisions = {}, {}, {}, [], []
        for acc, (genus, item) in pending.items():
            path, header, seq = source_file(repo, genus, acc)
            require(entries[acc].in_database and policy.rules.get(acc) == ("excluded", "start_revision_pending")
                    and path.relative_to(repo.root).as_posix() == item["path"]
                    and sha(seq.encode()) == item["original_sha256"], "Pending revision no longer matches " + acc)
            new = trimmed(seq, item["start_nt"], acc)
            require(sha(new.encode()) == item["revised_sha256"], "Revision checksum mismatch")
            paths[acc], headers[acc], revised[acc] = path, header, new
            raw["files"].setdefault(genus, {"hosts": {}})["hosts"][acc] = fields(item["header"])["HOST"]
            issues = policy.quality(new)
            if (item["actor"] == "SCANellome-auto-start"
                    and (fields(item["header"])["SPECIES"], seq[:3]) in exceptions):
                issues = ["start_exception_added"]
            if issues:
                decisions.append((genus, acc, "review", "+".join(issues)))
            else:
                passing.append((acc, new, genus, acc))
        comparator = Comparator(threads=threads)
        try:
            with tempfile.TemporaryDirectory(dir=work) as stage:
                accepted = classify_batch(
                    repo, passing, refs, comparator, read_ictv(repo.src), reference_flags(repo, refs, raw, policy),
                    raw, Path(stage), work, decisions, quality_gate=CandidateQualityGate(refs, hidden),
                    previous_by_genus=baselines, revision_paths=paths)
        finally:
            comparator.close()
        require(len(decisions) == len(pending) and {d[1] for d in decisions} == set(pending),
                "Incomplete start revision decisions")
        write_tsv(work / "decisions.tsv", ["genus", "accession", "status", "reason"], sorted(decisions))
        changes.enter_context(guard_revisions(repo, reviews, paths.values()))
        for genus, acc, status, reason in decisions:
            item = pending[acc][1]
            ok = acc in accepted
            item.update(status="accepted" if ok else "review", reason=reason)
            previous = Entry(**item["previous"])
            entries[acc] = Entry("integrated" if ok else "review",
                                 "start_revision" if ok else "start_revision_review",
                                 True, previous.in_history, previous.source + "|start_revision")
            if ok:
                atomic_bytes(paths[acc], f">{headers[acc]}\n{revised[acc]}\n".encode())
            else:
                observations.setdefault(genus, []).append(dict(
                    accession=acc, sequence=revised[acc], kind="orf1", header=item["header"],
                    reasons=["start_revision:" + reason], origin=item["request_id"]))
        atomic_bytes(repo.history, encode(entries))
        refresh_json(repo.src)
        print(f"ORF1 start revisions - {len(accepted)} accepted, {len(pending)-len(accepted)} held", flush=True)
    return reviews


def verify_replacement(repo, base, name, names):
    """An artifact cannot authorize its own overwrite. Read the queue from Git."""
    from .candidate_actions import git
    from .candidate_artifacts import require as trusted

    message = "Existing database sequences cannot be replaced or deleted without a committed start revision"
    path = Path(name)
    genus = path.parts[1].removeprefix("db_").split("-")[0]
    acc = path.name.split(".")[0]
    ledger = "candidates/" + genus + "/review.json"
    trusted({ledger, "src/accessions.tsv", "src/accessions.json", "candidates/" + genus + "/state.json"} <= set(names)
            and git(repo, "ls-tree", base, "--", ledger), message)
    old = json.loads(git(repo, "show", base + ":" + ledger))
    history = old.get("start_revisions", {}).get(acc, [])
    trusted(history and history[-1]["status"] == "pending", message)
    item = history[-1]
    (header, seq), = records(git(repo, "show", base + ":" + name).decode())
    trusted(item["path"] == name and accession(header) == acc and sha(seq.encode()) == item["original_sha256"], message)
    result = trimmed(seq, item["start_nt"], acc)
    trusted(sha(result.encode()) == item["revised_sha256"]
            and (repo / name).read_bytes() == f">{header}\n{result}\n".encode(), message)
    updated = load_candidate(repo, genus)
    new = json.loads(updated["files"]["review.json"])["start_revisions"][acc]
    trusted(new == history[:-1] + [dict(item, status="accepted", reason="single_species")], message)
    trusted(parse((repo / "src/accessions.tsv").read_bytes())[acc].reason == "start_revision", message)
