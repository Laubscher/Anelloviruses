"""Explicit exclusions of open quality reviews, bound to one candidate snapshot."""

from collections import defaultdict
from dataclasses import replace
import json

from .acquisition import require
from .candidate_state import review_key, sha
from .core import accession, inventory, records
from .registry import reason_code
from .start_revision import guard_revisions, source_file


def _checked(files, state, name):
    raw = files[name]
    if sha(raw) != state[name.split(".")[0] + "_sha256"]:
        raise ValueError("Candidate snapshot mismatch")
    return raw


def _verified(files, key, row):
    digest = row["sequence_sha256"]
    name = "sequences/" + digest + ".fasta"
    raw = files[name]
    if row["sequence_file"] != name or sha(raw) != row["file_sha256"]:
        return False
    (header, seq), = records(raw.decode("ascii"))
    return header == digest == sha(seq.encode()) and review_key(row["accession"], seq) == key


def eligible_removals(genus, bundle):
    """Map the unique ORF1 review ID to its accession. Never infer a decision from a source alone."""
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
                if reason.startswith("terminal_qc:"):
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
                  or not (reason.startswith("candidate_qc:") or reason == "possible_internal_stop")):
                continue
            eligible[key] = acc
        except (KeyError, TypeError, ValueError, AttributeError):
            continue
    return eligible


def exclude(repo, genus, request, bundle, review, entries, changes):
    require(request["action"] == "exclude" and not request.get("species") and request.get("actor")
            and request.get("request_id") and request.get("expected_state_sha256") == bundle["state_sha256"],
            "Submit the exclusion from the current candidate review")
    key = request["review_id"]
    acc = eligible_removals(genus, bundle).get(key)
    require(acc and acc in entries, "Choose a unique open quality review")
    row, entry = review["records"][key], entries[acc]
    if acc in json.loads(bundle["files"]["members.json"]):
        require(entry.in_database and entry.status == "integrated", "Current registry does not match the reviewed member")
        _, _, source = source_file(repo, genus, acc)
        require(sha(source.encode()) == row["sequence_sha256"], "Reviewed sequence has changed")
    else:
        require(not entry.in_database and entry.status == "review" and acc not in inventory(repo.src)[1]
                and entry.reason == reason_code(row["reasons"][0]), "Quality hold is no longer current")
    require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
    changes.enter_context(guard_revisions(repo, [genus], []))
    entries[acc] = replace(entry, status="excluded", reason="manual_exclusion", source=entry.source + "|candidate_review")
    for item in review["records"].values():
        if item["status"] == "open" and item["accession"] == acc:
            item.update(status="rejected", resolution=request)
