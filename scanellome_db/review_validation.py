"""Eligibility and deterministic decisions shared by Review and candidate trees."""

from dataclasses import replace
import json
import os
from pathlib import Path
import tempfile

from .acquisition import require
from .candidate_state import json_bytes, review_key, sha
from .config import genus_directories
from .core import accession, atomic_bytes, inventory, records, validate_orf1
from .metadata import accession_filename, fields, species_name
from .no_hit import review_sets
from .no_hit_review import _new_files, guard_additions, split_target, verify_assignment
from .registry import Entry, reason_code, release_entry
from .review_edit import ReviewLookup, correction_host
from .review_monitor import clear_monitor, register_monitor, update_monitors
from .review_reasons import eligible_rechecks
from .review_removal import _checked, _verified
from .start_revision import source_file


WARNINGS = {"short_n_terminus", "long_n_terminus", "short_c_terminus", "long_c_terminus",
            "possible_frameshift", "possible_internal_stop"}


def eligible_validations(genus, bundle, lookup=None):
    result = {}
    try:
        files, state = bundle["files"], bundle["state"]
        lookup = lookup or ReviewLookup(bundle)
        review = lookup.review
        if state["genus"] != genus or review["genus"] != genus:
            return {}
        members = lookup.members
        reps = {accession(h): sha(s.encode()) for h, s in records(
            _checked(files, state, "representatives.fasta").decode())}
        ready = None
        for key, acc in lookup.removals(genus).items():
            row = review["records"][key]
            reason, = row["reasons"]
            try:
                if acc not in members and lookup.stored(acc) == "":
                    continue
                if reason == "ready_for_validation":
                    _check_prior(review, row, key)
                    if ready is None:
                        ready = eligible_rechecks(genus, bundle)
                    if ready.get(key) == acc:
                        result[key] = acc
                    continue
            except (AttributeError, KeyError, TypeError, ValueError):
                # Bad evidence for one accession must not hide unrelated approvals.
                continue
            if reason == "possible_internal_stop" or (
                    reason.startswith(("terminal_qc:", "candidate_qc:")) and reason.split(":", 1)[1] in WARNINGS):
                result[key] = acc
            elif reason.startswith("candidate_tree:") and reps.get(acc) == row["sequence_sha256"]:
                result[key] = acc
        open_cases = {r["accession"] for r in review["records"].values() if r["status"] == "open"}
        for acc, watch in review.get("monitored", {}).items():
            key = watch["review_id"]
            row, member = review["records"][key], members.get(acc, {})
            if (acc not in open_cases and acc not in review.get("withdrawn", {})
                    and row["accession"] == acc and row["status"] == "validated" and "orf1" in row["kinds"]
                    and member.get("status") == "eligible" and _verified(files, key, row)
                    and member["sequence_sha256"] == row["sequence_sha256"] == watch["sequence_sha256"]):
                result[key] = acc
    except (AttributeError, KeyError, TypeError, ValueError):
        return {}
    return result


def _check_prior(review, row, key):
    if row["reasons"] != ["ready_for_validation"]:
        return
    check = row.get("recheck", {})
    recorded = check.get("request_id")
    checks = [d for d in review.get("decisions", ()) if d.get("request_id") == recorded]
    if recorded and not checks and recorded in review.get("automatic_rechecks", {}):
        from .auto_reference_recheck import verified_recheck

        require(verified_recheck(review, row, key), "No matching automatic recheck")
        return
    require(recorded and len(checks) == 1 and checks[0].get("action") == "recheck"
            and key in checks[0].get("review_ids", ()) and sha(json_bytes(checks[0])) in row["origins"]
            and check.get("sequence_sha256") == row["sequence_sha256"], "No matching recheck decision")


def _targets(repo, genus, new, output, threads):
    from .policy import CurationPolicy
    from .review_edit import _check_records

    policy = CurationPolicy.load(repo.curation)
    queries = {}
    for acc, (seq, host, row) in new.items():
        validate_orf1(seq, acc)
        require(set(policy.quality(seq)) <= set(row["reasons"]) & {"possible_internal_stop"},
                "The quality checks changed for " + acc)
        queries[acc] = (seq, host)
    details = {}
    with tempfile.TemporaryDirectory(dir=output) as tmp:
        accepted, decisions = _check_records(repo, genus, queries, Path(tmp), output / "validation",
                                             threads, policy, recheck=details)
    require(not accepted and sorted(k for _, k, _, _ in decisions) == sorted(new),
            "Incomplete validation results")
    paths = {}
    for _, acc, status, reason in decisions:
        _, host, row = new[acc]
        require(status == "review" and acc in details and
                (reason == "ready_for_validation" or row["reasons"] == [reason]),
                "Review the current assignment for " + acc + " - " + reason)
        species = details[acc]["species"]
        folders = [d / species for d in genus_directories(repo.src, genus) if (d / species).is_dir()]
        require(len(folders) == 1, "Expected one matching species folder")
        path = folders[0] / accession_filename(repo, acc, host)
        require(not os.path.lexists(path) and not any(p.is_symlink() for p in path.parents),
                "Individual FASTA path conflict")
        paths[acc] = path
    return paths


def _assignments(repo, bundle, review, releases, output, replay):
    """Plan all assignments against the same holds, references and species numbers."""
    from .candidate_quality import CandidateQualityGate
    from .candidate_review import _release, _release_references

    files, genus = bundle["files"], review["genus"]
    existing = (h for h, _ in records(_checked(files, bundle["state"], "all_sequences.fasta").decode()))
    unassigned, multiple = review_sets(genus, bundle, existing)
    planned, folders, table = {}, {}, None
    gate = None
    for acc, decision in releases.items():
        key, target = decision["review_id"], decision["species"]
        row = review["records"][key]
        seq = unassigned.get(acc) or multiple.get(acc)
        require(seq and review_key(acc, seq) == key, "Choose a verified open assignment for " + acc)
        if acc in unassigned:
            group, species, host = split_target(genus, target)
            require(species not in folders, "Choose each new species only once per batch")
            folders[species] = repo.src / f"db_{genus}-{group}" / species
            if not replay:
                _, table, path = _new_files(repo, genus, bundle, target, acc, seq, previous=table)
        else:
            result = row["recombination"]
            species, host = target, result.get("host")
            require(result["status"] in {"signal", "no_signal"} and species in result["species"]
                    and species.startswith(genus + "-") and isinstance(host, str) and host.strip(),
                    "Choose a screened matching species with a known host for " + acc)
            if not replay:
                if gate is None:
                    refs, policy = _release_references(repo, output)
                    gate = CandidateQualityGate(refs, policy.rules)
                path = _release(repo, genus, acc, seq, target, result, refs, policy, gate)
        if replay:
            path, _, original = source_file(repo, genus, acc)
            require(original == seq and path.name == accession_filename(repo, acc, host)
                    and path.parent.name == species and (acc not in unassigned or path.parent == folders[species]),
                    "Unexpected assignment for " + acc)
        planned[acc] = (seq, host, species, path)
    return planned, folders.values(), table


def apply_selection(repo, bundle, review, entries, choices, *, output=None, threads=None, changes=None):
    """Check the full selection before writing one new file. Replay never writes."""
    files, genus = bundle["files"], review["genus"]
    lookup = ReviewLookup(bundle)
    members = lookup.members
    valid = eligible_validations(genus, bundle, lookup) if any(d["action"] == "accept_review" for d in choices) else {}
    removable = lookup.removals(genus) if any(d["action"] == "exclude" for d in choices) else {}
    accepted, excluded, new, locations, selected = {}, set(), {}, {}, {}
    releases, folders, table = {}, (), None
    replay = changes is None
    present = None if replay else inventory(repo.src)[1]
    for decision in choices:
        key = decision["review_id"]
        if decision["action"] == "release":
            row = review["records"][key]
            acc = row["accession"]
            entry = entries.get(acc)
            require(entry and acc not in selected and acc not in members and not entry.in_database
                    and entry.status == "review" and row["reasons"] == [entry.reason]
                    and (replay or acc not in present), "Assignment hold is no longer current for " + acc)
            selected[acc] = releases[acc] = decision
            continue
        exclude = decision["action"] == "exclude"
        acc = (removable if exclude else valid).get(key)
        require(acc and acc in entries and acc not in selected, "Check eligibility before validation or exclusion. Reload Review.")
        row, entry = review["records"][key], entries[acc]
        if decision.get("monitor") and acc in review.get("monitored", {}):
            require(review["monitored"][acc].get("attention") is True,
                    "This record is already monitored and has no new alternatives")
        selected[acc] = decision
        if row.get("metadata_only"):
            require(exclude and acc not in members, "A download without ORF1 cannot be accepted")
            seq = None
        else:
            seq = records(files[row["sequence_file"]].decode("ascii"))[0][1]
        if acc in members:
            require("host" not in decision and entry.in_database and entry.status == "integrated",
                    "Existing member or host changed")
            path, _, original = source_file(repo, genus, acc)
            require(original == seq and members[acc]["sequence_sha256"] == row["sequence_sha256"],
                    "The individual record changed")
            locations[acc] = path
        else:
            require(not entry.in_database and not entry.in_history and entry.status == "review"
                    and (replay or acc not in present) and entry.reason == reason_code(row["reasons"][0]),
                    "Review hold is no longer current")
        if exclude:
            excluded.add(acc)
        elif acc in members:
            accepted[acc] = (seq, None, None)
        else:
            _check_prior(review, row, key)
            new[acc] = (seq, correction_host(repo, bundle, acc, decision, lookup=lookup), row)
    if new:
        if replay:
            for acc in new:
                locations[acc], _, original = source_file(repo, genus, acc)
                require(original == new[acc][0], "Unexpected approved sequence")
        else:
            locations.update(_targets(repo, genus, new, output, threads))
        for acc, (seq, host, row) in new.items():
            species = locations[acc].parent.name
            require(species == row.get("recheck", {}).get("species", species),
                    "Assignment changed for " + acc + ". Reload Review before validation.")
            accepted[acc] = (seq, host, species)
    if releases:
        planned, folders, table = _assignments(repo, bundle, review, releases, output, replay)
        for acc, (seq, host, species, path) in planned.items():
            locations[acc] = path
            accepted[acc] = (seq, host, species)
    for acc, decision in selected.items():
        old = entries[acc]
        source = old.source if old.source.endswith("|candidate_review") else old.source + "|candidate_review"
        if acc in excluded:
            entries[acc] = replace(old, status="excluded", reason="manual_exclusion", source=source)
        elif acc in releases:
            entries[acc] = release_entry(locations[acc].parent.name)
        else:
            reason = "monitored" if decision.get("monitor") else "review_accepted"
            entries[acc] = Entry("integrated", reason, True, old.in_history or acc in new, source)
        for item in review["records"].values():
            if item["status"] == "open" and item["accession"] == acc:
                item.update(status="rejected" if acc in excluded else "validated", resolution=decision)
        if decision.get("monitor"):
            register_monitor(review, decision["review_id"], locations[acc].parent.name, {"members.json": members})
        else:
            clear_monitor(review, acc)
    if not replay:
        require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
        additions = [acc for acc in accepted if acc not in members]
        paths = [locations[acc] for acc in additions]
        ictv = repo.src / "lookUpTable/ICTV.csv"
        if table is not None:
            paths.append(ictv)
        changes.enter_context(guard_additions(repo, genus, paths, folders))
        for acc in additions:
            seq = accepted[acc][0]
            with locations[acc].open("xb") as stream:
                stream.write(f">{acc}\n{seq}\n".encode("ascii"))
        if table is not None:
            atomic_bytes(ictv, table)
    return accepted, excluded


def refresh_monitors(review, files, previous, decision=None):
    if not review.get("monitored"):
        return
    choices = decision.get("decisions", [decision]) if decision else []
    baseline = {review["records"][d["review_id"]]["accession"] for d in choices if d.get("monitor")}
    update_monitors(review, files, previous=previous, baseline=baseline)


def verify_selection(bundle, request, review, members):
    require(review.get("decisions", [])[-1:] == [request], "Review decision missing")
    files = bundle["files"]
    rows = records(files["all_sequences.fasta"].decode())
    exports = {accession(h): sha(s.encode()) for h, s in rows}
    headers = {accession(h): h for h, _ in rows}
    reps = {accession(h): sha(s.encode()) for h, s in records(files["representatives.fasta"].decode())}
    omitted = {row["accession"] for row in json.loads(files["tree_snapshot.json"])["omitted_records"]}
    for item in request.get("decisions", [request]):
        row = review["records"][item["review_id"]]
        acc, digest = row["accession"], row["sequence_sha256"]
        if item["action"] == "exclude":
            require(row["status"] == "rejected" and acc not in exports and acc not in reps
                    and members.get(acc, {}).get("status") != "eligible", "Exclusion failed for " + acc)
        else:
            member = members.get(acc, {})
            require(row["status"] == "validated" and member.get("status") == "eligible"
                    and member.get("sequence_sha256") == digest
                    and (exports.get(acc) == digest or acc in omitted and reps.get(acc) == digest),
                    "Validation failed for " + acc)
        if item["action"] == "release":
            species = item["species"]
            if row["reasons"] == ["no_hit"]:
                verify_assignment(review["genus"], bundle, item, row)
                species = split_target(review["genus"], species)[1]
            else:
                require(acc in headers and fields(headers[acc])["SPECIES"] == species_name(review["genus"], species),
                        "Species differs from the assignment for " + acc)
            if item.get("monitor"):
                require(review.get("monitored", {}).get(acc, {}).get("species") == species,
                        "Monitoring the wrong species for " + acc)
        require((acc in review.get("monitored", {})) == bool(item.get("monitor")),
                "Monitoring status changed for " + acc)
