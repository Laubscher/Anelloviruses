"""Eligibility and deterministic decisions shared by Review and candidate trees."""

from dataclasses import replace
import json
import os
from pathlib import Path
import tempfile

from .acquisition import require
from .candidate_state import json_bytes, sha
from .config import genus_directories
from .core import accession, inventory, records, validate_orf1
from .metadata import accession_filename
from .registry import Entry, reason_code
from .review_edit import _stored_host, correction_host
from .review_monitor import clear_monitor, register_monitor, update_monitors
from .review_reasons import eligible_rechecks
from .review_removal import _checked, _verified, eligible_removals
from .start_revision import guard_revisions, source_file


WARNINGS = {"short_n_terminus", "long_n_terminus", "short_c_terminus", "long_c_terminus",
            "possible_frameshift", "possible_internal_stop"}


def validation_needs_host(bundle, acc):
    return acc not in json.loads(bundle["files"]["members.json"]) and _stored_host(bundle, acc) is None


def eligible_validations(genus, bundle):
    result = {}
    try:
        files, state = bundle["files"], bundle["state"]
        if state["genus"] != genus:
            return {}
        review = json.loads(_checked(files, state, "review.json"))
        members = json.loads(_checked(files, state, "members.json"))
        reps = {accession(h): sha(s.encode()) for h, s in records(
            _checked(files, state, "representatives.fasta").decode())}
        ready = eligible_rechecks(genus, bundle)
        for key, acc in eligible_removals(genus, bundle).items():
            row = review["records"][key]
            reason, = row["reasons"]
            if acc not in members and _stored_host(bundle, acc) == "":
                continue
            if reason == "ready_for_validation" and ready.get(key) == acc:
                result[key] = acc
            elif reason == "possible_internal_stop" or (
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


def apply_selection(repo, bundle, review, entries, choices, *, output=None, threads=None, changes=None):
    """Check the full selection before writing one new file. Replay never writes."""
    files, genus = bundle["files"], review["genus"]
    members = json.loads(files["members.json"])
    valid = eligible_validations(genus, bundle)
    removable = eligible_removals(genus, bundle)
    accepted, excluded, new, locations, selected = {}, set(), {}, {}, {}
    replay = changes is None
    present = None if replay else inventory(repo.src)[1]
    for decision in choices:
        key = decision["review_id"]
        exclude = decision["action"] == "exclude"
        acc = (removable if exclude else valid).get(key)
        require(acc and acc in entries and acc not in selected, "Recheck this record before validation or exclusion")
        row, entry = review["records"][key], entries[acc]
        selected[acc] = decision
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
            new[acc] = (seq, correction_host(repo, bundle, acc, decision), row)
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
                    "Assignment changed. Recheck before validation.")
            accepted[acc] = (seq, host, species)
    for acc, decision in selected.items():
        old = entries[acc]
        source = old.source if old.source.endswith("|candidate_review") else old.source + "|candidate_review"
        if acc in excluded:
            entries[acc] = replace(old, status="excluded", reason="manual_exclusion", source=source)
        else:
            reason = "monitored" if decision.get("monitor") else "review_accepted"
            entries[acc] = Entry("integrated", reason, True, old.in_history or acc in new, source)
        for item in review["records"].values():
            if item["status"] == "open" and item["accession"] == acc:
                item.update(status="rejected" if acc in excluded else "validated", resolution=decision)
        if decision.get("monitor"):
            register_monitor(review, decision["review_id"], locations[acc].parent.name, files)
        else:
            clear_monitor(review, acc)
    if not replay:
        require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
        changes.enter_context(guard_revisions(repo, [genus], [locations[acc] for acc in new]))
        for acc, (seq, _, _) in new.items():
            with locations[acc].open("xb") as stream:
                stream.write(f">{acc}\n{seq}\n".encode("ascii"))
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
    exports = {accession(h): sha(s.encode()) for h, s in records(files["all_sequences.fasta"].decode())}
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
        require((acc in review.get("monitored", {})) == bool(item.get("monitor")),
                "Monitoring status changed for " + acc)
