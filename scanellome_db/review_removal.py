"""Explicit exclusions of open quality reviews, bound to one candidate snapshot."""

from collections import defaultdict
from dataclasses import replace
import json
import re

from .acquisition import require
from .candidate_state import metadata_only, review_key, sha
from .core import accession, inventory, records
from .genus_queue import PARTIAL
from .registry import reason_code
from .start_revision import guard_revisions, source_file


START_REVIEWS = {"start_no_complete_atg", "start_assignment_changed", "start_quality_failed"}


def _checked(files, state, name):
    raw = files[name]
    if sha(raw) != state[name.split(".")[0] + "_sha256"]:
        raise ValueError("Candidate snapshot mismatch")
    return raw


def _verified(files, key, row):
    if metadata_only(key, row):
        return True
    digest = row["sequence_sha256"]
    name = "sequences/" + digest + ".fasta"
    raw = files[name]
    if row["sequence_file"] != name or sha(raw) != row["file_sha256"]:
        return False
    (header, seq), = records(raw.decode("ascii"))
    return header == digest == sha(seq.encode()) and review_key(row["accession"], seq) == key


def eligible_removals(genus, bundle):
    """Allow explicit quality decisions, including proven partial downloads with no ORF1."""
    try:
        state, files = bundle["state"], bundle["files"]
        review = json.loads(_checked(files, state, "review.json"))
        if state["genus"] != genus or review["genus"] != genus:
            return {}
        active = defaultdict(list)
        for key, row in review["records"].items():
            if row["status"] == "open":
                active[row["accession"]].append((key, row))
        if not active:
            return {}
        members = json.loads(_checked(files, state, "members.json"))
        tree = json.loads(_checked(files, state, "tree_snapshot.json"))
        omitted = {v["accession"]: v["reason"] for v in tree.get("omitted_records", [])}
        reps = {accession(h): sha(seq.encode()) for h, seq in
                records(_checked(files, state, "representatives.fasta").decode())}
        if sorted(reps) != tree["representatives"]:
            return {}
        blocked = set(review.get("withdrawn", {})) | set(review.get("start_revisions", {}))
        blocked.update(accession(h) for h, _ in records(_checked(files, state, "all_sequences.fasta").decode()))
        blocked.update(m["representative"] for a, m in members.items()
                       if m.get("status") == "eligible" and m.get("representative") != a and m.get("representative"))
    except (AttributeError, KeyError, TypeError, ValueError):
        return {}

    eligible = {}
    for acc, items in active.items():
        try:
            if acc in blocked or accession(acc) != acc or len(items) > 2:
                continue
            if len(items) == 1 and items[0][1]["kinds"] == ["download"]:
                key, row = items[0]
                if (acc not in members and row.get("registry_status_at_hold") == "review"
                        and "recombination" not in row and _verified(files, key, row)
                        and any(row["reasons"] == [p + "+no_complete_ORF"] for p in PARTIAL)):
                    eligible[key] = acc
                continue
            (key, row), = [(k, r) for k, r in items if "orf1" in r["kinds"]]
            if sorted(tuple(r["kinds"]) for _, r in items) not in (
                    [("orf1",)], [("download", "orf1")], [("download",), ("orf1",)]):
                continue
            if any("recombination" in r or r["reasons"] != row["reasons"] or not _verified(files, k, r)
                   for k, r in items):
                continue
            reason, = row["reasons"]
            member = members.get(acc)
            if member is not None:
                if member["sequence_sha256"] != row["sequence_sha256"]:
                    continue
                if reason.startswith("terminal_qc:") or reason in START_REVIEWS:
                    if row.get("registry_status_at_hold") != "integrated" or acc in reps or member["status"] != "review":
                        continue
                elif reason.startswith("candidate_tree:") and omitted.get(acc) == reason.split(":", 1)[1]:
                    if acc in reps:
                        if member["status"] != "eligible" or member.get("representative") != acc or reps[acc] != row["sequence_sha256"]:
                            continue
                    elif member["status"] != "review":
                        continue
                else:
                    continue
            elif (acc in reps or any(r.get("registry_status_at_hold") != "review" for _, r in items)
                  or not (reason in START_REVIEWS or reason.startswith("candidate_qc:") or reason == "possible_internal_stop"
                          or reason == "ready_for_validation" and row.get("recheck", {}).get("species"))):
                continue
            eligible[key] = acc
        except (KeyError, TypeError, ValueError, AttributeError):
            continue
    return eligible


def validate_review_ids(request):
    keys = request.get("review_ids")
    require(request.get("action") == "exclude" and request.get("species") == ""
            and "review_id" not in request and "accessions" not in request
            and isinstance(keys, list) and 2 <= len(keys) <= 100
            and all(isinstance(k, str) and re.fullmatch("[0-9a-f]{64}", k) for k in keys)
            and len(keys) == len(set(keys)), "Select 2 to 100 distinct quality reviews for exclusion")
    return keys


def exclude(repo, genus, request, bundle, review, entries, changes):
    require(request["action"] == "exclude" and not request.get("species") and request.get("actor")
            and request.get("genus", genus) == genus
            and request.get("request_id") and request.get("expected_state_sha256") == bundle["state_sha256"],
            "Submit the exclusion from the current candidate review")
    bulk = "review_ids" in request
    keys = validate_review_ids(request) if bulk else [request["review_id"]]
    eligible = eligible_removals(genus, bundle)
    require(eligible, "Choose a unique open quality review")
    members = json.loads(bundle["files"]["members.json"])
    reps = set(json.loads(bundle["files"]["tree_snapshot.json"])["representatives"]) if bulk else set()
    selected = {}
    existing = None
    for key in keys:
        acc = eligible.get(key)
        require(acc and acc in entries and acc not in selected, "Choose a unique open quality review")
        require(acc not in reps, "Review each representative separately")
        row, entry = review["records"][key], entries[acc]
        if acc in members:
            require(entry.in_database and entry.status == "integrated", "Current registry does not match the reviewed member")
            _, _, source = source_file(repo, genus, acc)
            require(sha(source.encode()) == row["sequence_sha256"], "Reviewed sequence has changed")
        else:
            if existing is None:
                existing = inventory(repo.src)[1]
            require(not entry.in_database and entry.status == "review" and acc not in existing
                    and entry.reason == reason_code(row["reasons"][0]), "Quality hold is no longer current")
        selected[acc] = key
    require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
    changes.enter_context(guard_revisions(repo, [genus], []))
    for acc in selected:
        entry = entries[acc]
        entries[acc] = replace(entry, status="excluded", reason="manual_exclusion", source=entry.source + "|candidate_review")
    resolution = {k: v for k, v in request.items() if k != "review_ids"}
    for item in review["records"].values():
        if item["status"] == "open" and item["accession"] in selected:
            item.update(status="rejected", resolution=dict(resolution, review_id=selected[item["accession"]]))
