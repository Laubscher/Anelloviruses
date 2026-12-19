"""Recheck archived review records. Admission requires a separate, current approval."""

from dataclasses import replace
import json
import re
from pathlib import Path
import tempfile

from .acquisition import require
from .candidate_state import install_candidate, json_bytes, load_candidate, sha, snapshot_files
from .core import InvalidORF1, inventory, records, validate_orf1
from .registry import Entry, reason_code
from .review_reasons import eligible_rechecks, normalize_review, replace_reasons
from .review_removal import _checked


def normalized_bundle(bundle, entries):
    if not entries:
        return bundle
    review = json.loads(_checked(bundle["files"], bundle["state"], "review.json"))
    if not normalize_review(review, entries):
        return bundle
    raw = json_bytes(review)
    return dict(bundle, files={**bundle["files"], "review.json": raw},
                state=dict(bundle["state"], review_sha256=sha(raw)))


def validate_request(request):
    from .review_edit import _host_name

    action = request.get("action")
    common = {"action", "schema", "genus", "request_id", "expected_state_sha256", "actor", "origin", "run_id"}
    if action == "recheck":
        keys = request.get("review_ids")
        require(request.keys() - common == {"review_ids"} and isinstance(keys, list)
                and 1 <= len(keys) <= 100, "Choose 1 to 100 reviews to recheck")
    else:
        require(action == "accept_review" and request.keys() - common in ({"review_id"}, {"review_id", "host"})
                and ("host" not in request or _host_name(request["host"])), "Choose a single rechecked record")
        keys = [request["review_id"]]
    require(all(isinstance(k, str) and re.fullmatch(r"[a-f0-9]{64}", k) for k in keys)
            and len(keys) == len(set(keys)), "Choose distinct review IDs")
    return keys


def _selected(genus, request, bundle, review, entries):
    keys = validate_request(request)
    require(request.get("genus", genus) == genus and request.get("actor") and request.get("request_id")
            and request.get("expected_state_sha256") == bundle["state_sha256"],
            "Reload the current candidate review")
    eligible = eligible_rechecks(genus, bundle)
    selected = {}
    for key in keys:
        acc = eligible.get(key)
        require(acc and acc in entries and acc not in selected, "Select an open, verified hold")
        row, entry = review["records"][key], entries[acc]
        require(not entry.in_database and not entry.in_history and entry.status == row["registry_status_at_hold"]
                and entry.reason == reason_code("+".join(row["reasons"])), "Review hold is no longer current")
        if request["action"] == "accept_review":
            require(row["reasons"] == ["ready_for_validation"], "Recheck this record before validation")
            recorded = row["recheck"].get("request_id")
            checks = [d for d in review.get("decisions", ()) if d.get("request_id") == recorded]
            require(recorded and len(checks) == 1 and checks[0].get("action") == "recheck"
                    and key in checks[0].get("review_ids", ()) and sha(json_bytes(checks[0])) in row["origins"],
                    "No matching recheck decision")
        selected[acc] = row
    return selected


def _sequence(bundle, row):
    return records(bundle["files"][row["sequence_file"]].decode("ascii"))[0][1]


def _evaluate(repo, genus, bundle, selected, output, threads, policy):
    from .review_edit import _check_records, _stored_host

    queries, results, details = {}, {}, {}
    for acc, row in selected.items():
        seq = _sequence(bundle, row)
        try:
            validate_orf1(seq, acc)
        except InvalidORF1:
            results[acc] = ("candidate_qc:invalid_orf", {})
            continue
        if policy.quality(seq):
            results[acc] = ("recheck_unresolved", {"issue": "Quality checks incomplete"})
            continue
        host = _stored_host(bundle, acc)
        if host == "":
            results[acc] = ("host_unverified", {})
            continue
        queries[acc] = (seq, host or "")
    if queries:
        with tempfile.TemporaryDirectory(dir=output) as temp:
            accepted, decisions = _check_records(repo, genus, queries, Path(temp), output / "recheck",
                                                  threads, policy, recheck=details)
        require(not accepted and sorted(k for _, k, _, _ in decisions) == sorted(queries),
                "Incomplete recheck results")
        for _, acc, status, reason in decisions:
            if acc in details and (status == "deferred" or reason == "ready_for_validation"
                                   or reason.startswith("candidate_qc:")):
                results[acc] = (reason, details[acc])
            elif reason.startswith("classification_error"):
                results[acc] = ("recheck_unresolved", {"issue": "Classification incomplete"})
            else:
                results[acc] = ("recheck_assignment_changed", {"issue": reason.split("+")[0]})
    return results


def _record(review, entries, selected, request, results):
    from .review_reasons import _RECHECK, _allowed

    origin = sha(json_bytes(request))
    for acc, row in selected.items():
        reason, check = results[acc]
        reasons = sorted(set(reason.split("+")))
        ready = reasons == ["ready_for_validation"]
        quality = len(reasons) == 1 and re.fullmatch(r"candidate_qc:[a-z][a-z0-9_]*", reason)
        require(ready or quality or _allowed(reasons, _RECHECK), "Unexpected recheck outcome")
        if "species" in check or ready:
            require(set(check) == {"species", "reference"}
                    and re.fullmatch(re.escape(review["genus"]) + r"-[a-zA-Z0-9_%&.-]+", check["species"])
                    and re.fullmatch(r"[A-Za-z0-9_.-]+", check["reference"]), "Invalid recheck assignment")
        else:
            require(not check or (set(check) == {"issue"} and re.fullmatch(r"[A-Za-z0-9_ =.-]{1,120}", check["issue"])),
                    "Invalid review details")
        status = "review" if ready or quality else "deferred"
        entries[acc] = replace(entries[acc], reason=reason_code("+".join(reasons)), status=status)
        for item in review["records"].values():
            if item["accession"] == acc and item["status"] == "open":
                replace_reasons(item, reasons, status, origin)
                item["recheck"] = dict(check, request_id=request["request_id"], sequence_sha256=row["sequence_sha256"])


def _approval(repo, bundle, review, entries, selected, request):
    from .review_edit import correction_host

    (acc, row), = selected.items()
    require(row["recheck"].get("sequence_sha256") == row["sequence_sha256"], "Recheck the current record")
    host = correction_host(repo, bundle, acc, request)
    entries[acc] = Entry("integrated", "review_accepted", True, True, entries[acc].source + "|candidate_review")
    for item in review["records"].values():
        if item["accession"] == acc and item["status"] == "open":
            item.update(status="validated", resolution=request)
    return acc, _sequence(bundle, row), host, row["recheck"]["species"]


def decide_checked(repo, genus, request, bundle, review, entries, output, threads, changes):
    from .policy import CurationPolicy
    from .review_edit import _classify
    from .start_revision import guard_revisions

    selected = _selected(genus, request, bundle, review, entries)
    require(not (repo.src / "accessions.json").is_symlink() and not selected.keys() & inventory(repo.src)[1],
            "Check the accession registry and existing files")
    policy = CurationPolicy.load(repo.curation)
    if request["action"] == "recheck":
        results = _evaluate(repo, genus, bundle, selected, output, threads, policy)
        changes.enter_context(guard_revisions(repo, [genus], []))
        _record(review, entries, selected, request, results)
        return
    acc, seq, host, species = _approval(repo, bundle, review, entries, selected, request)
    validate_orf1(seq, acc)
    require(not policy.quality(seq), "Recheck the current record")
    path = _classify(repo, genus, acc, seq, host, None, output, threads, policy)
    require(path.parent.name == species, "Assignment changed. Recheck before validation.")
    changes.enter_context(guard_revisions(repo, [genus], [path]))
    with path.open("xb") as stream:
        stream.write(f">{acc}\n{seq}\n".encode("ascii"))


def save_recheck(repo, genus, review, output):
    from .candidate_annotations import export_snapshot

    previous = load_candidate(repo, genus)
    state, files = previous["state"], previous["files"]
    require(review["decisions"][-1]["expected_state_sha256"] == previous["state_sha256"],
            "Candidate changed during recheck")
    updated, changed = snapshot_files(
        repo, genus, files["representatives.fasta"], json.loads(files["members.json"]), review,
        {k: v for k, v in files.items() if k.startswith("sequences/")},
        version=state["target_version"], counts=state["counts"], previous=previous)
    bundle = install_candidate(repo, genus, updated, expected_state_hash=previous["state_sha256"])
    export = export_snapshot(repo, genus, bundle, output)
    return dict(genus=genus, version=state["target_version"], status="ready",
                generation=bundle["state"]["generation"], state_sha256=bundle["state_sha256"],
                export=export, changed=changed)


def verify_transition(repo, original, current, request, before, after):
    review = json.loads(original["files"]["review.json"])
    actual = json.loads(current["files"]["review.json"])
    entries = before.copy()
    selected = _selected(review["genus"], request, original, review, entries)
    accepted = None
    if request["action"] == "recheck":
        results = {}
        for key in request["review_ids"]:
            row = actual["records"][key]
            check = {k: v for k, v in row["recheck"].items() if k not in {"request_id", "sequence_sha256"}}
            results[review["records"][key]["accession"]] = ("+".join(row["reasons"]), check)
        _record(review, entries, selected, request, results)
    else:
        accepted = _approval(repo, original, review, entries, selected, request)
    review.setdefault("decisions", []).append(request)
    require(actual == review and entries == after, "Changes do not match the submitted review request")
    return accepted
