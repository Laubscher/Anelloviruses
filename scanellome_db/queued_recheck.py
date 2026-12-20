"""Advance queued rechecks and explicit single assignments only for unchanged cases."""

import json
from pathlib import Path
import tempfile

from .candidate_actions import SHA, git
from .candidate_artifacts import ArtifactError, annotation_request_path, require
from .candidate_state import json_bytes, load_candidate
from .config import GENERA
from .registry import parse, reason_code
from .review_reasons import eligible_rechecks
from .review_recheck import validate_request
from .review_removal import _verified


CHANGED = "Candidate changed. Reload Review or the candidate tree and submit a new request."


def _assignment(request, bundle, ledger):
    key = request["review_id"]
    row = ledger["records"][key]
    acc, evidence = row["accession"], row["recombination"]
    require("orf1" in row["kinds"] and row["reasons"] == ["multiple_species"]
            and evidence["status"] in {"signal", "no_signal"}
            and evidence["sequence_sha256"] == row["sequence_sha256"]
            and isinstance(evidence["species"], list) and request["species"] in evidence["species"]
            and acc not in json.loads(bundle["files"]["members.json"])
            and acc not in ledger.get("monitored", {}), CHANGED)
    for name, sibling in ledger["records"].items():
        if sibling["accession"] == acc and sibling["status"] == "open":
            require(sibling["reasons"] == ["multiple_species"]
                    and (name == key or "orf1" not in sibling["kinds"])
                    and _verified(bundle["files"], name, sibling), CHANGED)
    return {key: acc}


def _cases(repo, ref, request, digest):
    genus = request["genus"]
    # Read committed data even during persistence, where the checkout already contains the payload.
    with tempfile.TemporaryDirectory(prefix="queued-recheck-") as stage:
        git(repo, "clone", "--quiet", "--shared", "--no-checkout", "--", str(Path(repo).resolve()), stage)
        git(stage, "checkout", ref, "--", "candidates/" + genus, "src/accessions.tsv")
        bundle = load_candidate(stage, genus)
    require(bundle and bundle["state_sha256"] == digest, CHANGED)
    ledger = json.loads(bundle["files"]["review.json"])
    require(all(d.get("request_id") != request["request_id"] for d in ledger.get("decisions", [])), CHANGED)
    release = request["action"] == "release"
    eligible = _assignment(request, bundle, ledger) if release else eligible_rechecks(genus, bundle)
    entries = parse(git(repo, "show", ref + ":src/accessions.tsv"))
    selected = set()
    for key in ([request["review_id"]] if release else request["review_ids"]):
        acc = eligible.get(key)
        require(acc and acc not in selected, CHANGED)
        row, entry = ledger["records"][key], entries[acc]
        require(row["status"] == "open" and not entry.in_database and not entry.in_history
                and entry.status == row["registry_status_at_hold"]
                and entry.reason == reason_code("+".join(row["reasons"])), CHANGED)
        selected.add(acc)
    rows = {k: row for k, row in ledger["records"].items() if row["accession"] in selected}
    return bundle["state"], (json_bytes(rows), {acc: entries[acc] for acc in selected})


def current_request(repo, request, origin, base, actual_digest):
    """Check immutable cases at submission and execution without rewriting the saved request."""
    expected = request.get("expected_state_sha256")
    if actual_digest and expected == actual_digest:
        return request
    try:
        fields = {"action", "schema", "genus", "request_id", "expected_state_sha256"}
        if request.get("action") == "release":
            fields |= {"review_id", "species"}
            require(isinstance(request.get("species"), str) and request["species"].strip(), CHANGED)
        else:
            require(request.get("action") == "recheck", CHANGED)
            fields.add("review_ids")
            validate_request(request)
        require(actual_digest and request.keys() == fields
                and request["schema"] == "scanellome-candidate-curation-request-v1"
                and request["genus"] in GENERA.values() and SHA.fullmatch(origin) and SHA.fullmatch(base), CHANGED)
        path = f".github/requests/curation/{request['genus']}/{request['request_id']}.json"
        require(annotation_request_path(path), CHANGED)
        git(repo, "merge-base", "--is-ancestor", origin, base)
        if request["action"] == "release":
            # Reject mixed pushes, changed taxonomy and newer requests concerning the same record.
            parent, = git(repo, "show", "-s", "--format=%P", origin).decode().split()
            require(git(repo, "diff", "--no-renames", "--name-status", "-z", parent, origin)
                    == b"A\0" + path.encode() + b"\0"
                    and not git(repo, "diff", "--name-only", origin, base, "--", "src/lookUpTable", "config"), CHANGED)
            newer = git(repo, "diff", "--no-renames", "--name-only", "-z", origin, base, "--", str(Path(path).parent))
            for name in newer.decode().split("\0"):
                if name:
                    require(annotation_request_path(name) and request["review_id"].encode() not in
                            git(repo, "show", base + ":" + name), CHANGED)
        raw = git(repo, "show", origin + ":" + path)
        require(json.loads(raw) == request and git(repo, "show", base + ":" + path) == raw, CHANGED)
        old, before = _cases(repo, origin, request, expected)
        new, after = _cases(repo, base, request, actual_digest)
        require(old["target_version"] == new["target_version"] and old["generation"] < new["generation"]
                and (new["generation"] > old["generation"] + 1 or new["parent_state_sha256"] == expected)
                and before == after, CHANGED)
    except (AttributeError, KeyError, OSError, RuntimeError, TypeError, ValueError) as error:
        raise ArtifactError(CHANGED) from error
    return dict(request, expected_state_sha256=actual_digest)
