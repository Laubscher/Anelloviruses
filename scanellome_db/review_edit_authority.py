"""Verify record changes against the committed request before restoring an artifact."""

import json
from pathlib import Path
import tempfile

from .candidate_actions import file_digest, git
from .candidate_artifacts import annotation_request_path, require
from .candidate_state import load_candidate, sha
from .core import accession, records
from .metadata import accession_filename, fields, group_name, species_name
from .registry import Entry, json_bytes, parse, reason_code
from .repository import Repository
from .review_edit import correction_host, eligible_corrections, validate_correction, verify_correction


DENIED = "Existing database sequences cannot be replaced or deleted without a committed review"
MISMATCH = "Correction does not match the submitted review request"


def _trigger(repo, info, env, push):
    origin, base = info["origin_sha"], info["base_sha"]
    parents = git(repo, "show", "-s", "--format=%P", origin).decode().split()
    if len(parents) != 1 or env is not None and env.get("GITHUB_EVENT_NAME") != "push":
        return None
    parent, = parents
    diff = git(repo, "diff", "--no-renames", "--name-status", "-z", parent, origin)
    parts = diff.split(b"\0")
    if len(parts) != 3 or parts[0] != b"A":
        return None
    name = parts[1].decode()
    if not name.startswith(".github/requests/curation/") or not annotation_request_path(name):
        return None
    require(git(repo, "ls-tree", origin, "--", name).startswith(b"100644 blob ")
            and int(git(repo, "cat-file", "-s", origin + ":" + name)) <= 65536, MISMATCH)
    data = git(repo, "show", origin + ":" + name)
    request = json.loads(data)
    if request.get("action") != "correct_orf1":
        return None
    require(not push or env is not None, MISMATCH)
    if env is not None:
        require(env.get("GITHUB_ACTOR") and env.get("GITHUB_SHA") == origin, MISMATCH)
        if env.get("GITHUB_EVENT_PATH"):
            event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
            require(event.get("after") == origin and event.get("before") == parent, MISMATCH)
    require(set(request) - {"host"} == {"action", "genus", "schema", "request_id", "expected_state_sha256",
                                        "review_id", "sequence_sha256", "sequence", "note"}
            and request["schema"] == "scanellome-candidate-curation-request-v1"
            and request["request_id"] == Path(name).stem and request["genus"] == Path(name).parent.name
            and git(repo, "show", base + ":" + name) == data, MISMATCH)
    validate_correction(request)
    return request


def _verify(repo, base, info, request, env, source, original, current, files):
    genus, key, seq = request["genus"], request["review_id"], request["sequence"]
    acc = eligible_corrections(genus, original, allow_missing_host="host" in request).get(key)
    require(acc and original["state_sha256"] == request["expected_state_sha256"]
            and current["state"].get("parent_state_sha256") == original["state_sha256"]
            and current["state"]["generation"] == original["state"]["generation"] + 1, MISMATCH)
    prior = json.loads(original["files"]["review.json"])
    require(prior["records"][key]["sequence_sha256"] == request["sequence_sha256"], MISMATCH)
    path = Path(source)
    expected = parse(git(repo, "show", base + ":src/accessions.tsv"))
    old = expected[acc]
    existing = [n for n in files if n.startswith("src/db_") and not n.startswith("src/db_Group")
                and n.endswith(".fasta") and Path(n).name.split(".")[0] == acc]
    if old.in_database:
        require("host" not in request and old.status == "integrated" and existing == [source] and
                acc in json.loads(original["files"]["members.json"]), MISMATCH)
        (header, previous), = records(git(repo, "show", base + ":" + source).decode())
        require(accession(header) == acc and sha(previous.encode()) == request["sequence_sha256"], MISMATCH)
    else:
        header = acc
        host = correction_host(Repository(repo), original, acc, request)
        require(old.status == "review" and not existing and source not in files and host
                and old.reason == reason_code(prior["records"][key]["reasons"][0])
                and acc not in json.loads(original["files"]["members.json"])
                and path.name == accession_filename(Repository(repo), acc, host)
                and git(repo, "ls-tree", base, "--", str(path.parent)).startswith(b"040000 tree "), MISMATCH)
        attrs, = [fields(h) for h, _ in records(current["files"]["all_sequences.fasta"].decode())
                  if accession(h) == acc]
        require(attrs["GENUS"] == genus and attrs["HOST"] == host
                and attrs["GROUP"] == group_name(genus, path.parent.parent.name)
                and attrs["SPECIES"] == species_name(genus, path.parent.name), MISMATCH)
    require((repo / source).read_bytes() == f">{header}\n{seq}\n".encode("ascii"), MISMATCH)
    expected[acc] = Entry("integrated", "orf1_correction", True, old.in_history if old.in_database else True,
                          old.source + "|candidate_review")
    raw = (repo / "src/accessions.tsv").read_bytes()
    require(parse(raw) == expected and (repo / "src/accessions.json").read_bytes() == json_bytes(raw), MISMATCH)
    ledger = json.loads(current["files"]["review.json"])
    actor = env["GITHUB_ACTOR"] if env else ledger["decisions"][-1].get("actor")
    record = {k: v for k, v in request.items() if k != "sequence"}
    reps = json.loads(original["files"]["tree_snapshot.json"])["representatives"]
    record.update(actor=actor, origin=info["origin_sha"], run_id=str(info["run_id"]), accession=acc,
                  revised_sha256=sha(seq.encode()), path=source, was_representative=acc in reps)
    require(actor and all(d.get("request_id") != request["request_id"] for d in prior.get("decisions", [])), MISMATCH)
    prior.setdefault("decisions", []).append(record)
    for row in prior["records"].values():
        if row["status"] == "open" and row["accession"] == acc:
            row.update(status="superseded", resolution=record)
    require(ledger == prior, MISMATCH)
    verify_correction(current, request, ledger, json.loads(current["files"]["members.json"]))


def verify_database_edits(repo, info, payload, env, push):
    names = [row["path"] for row in info["changes"]]
    sources = [s for s in names if s.startswith("src/db_")]
    request = _trigger(repo, info, env, push)
    if not sources:
        require(request is None, MISMATCH)
        return
    require(all(row["sha256"] for row in info["changes"] if row["path"].startswith("src/db_")), DENIED)
    base = info["base_sha"]
    files = set(git(repo, "ls-tree", "-r", "--name-only", "-z", base, "--", "src").decode().split("\0"))
    existing = sorted(files.intersection(sources))
    if not request and not existing:
        return
    genera = {Path(name).parts[1][3:].split("-")[0] for name in existing}
    if request:
        genus = request["genus"]
        prefix = f"candidates/{genus}/"
        require(len(sources) == 1 and sources[0].startswith("src/db_" + genus + "-")
                and {"src/accessions.tsv", "src/accessions.json", prefix + "review.json",
                     prefix + "members.json", prefix + "state.json"} <= set(names)
                and all(n in (sources[0], "src/accessions.tsv", "src/accessions.json") or
                        n.startswith(prefix) and "/" not in n[len(prefix):] for n in names), MISMATCH)
        genera = {genus}
    else:
        require(all(f"candidates/{g}/review.json" in names for g in genera), DENIED)

    # Keep verification separate from the checkout used to create the commit.
    with tempfile.TemporaryDirectory(prefix="candidate-review-") as tmp:
        stage = Path(tmp)
        git(repo, "clone", "--quiet", "--shared", "--no-checkout", "--", str(repo), str(stage))
        git(stage, "checkout", base, "--", "src/accessions.tsv", "src/lookUpTable/HOST.csv",
            *("candidates/" + g for g in sorted(genera)))
        original = load_candidate(stage, genus) if request else None
        for row in info["changes"]:
            name = row["path"]
            if not (name in sources or name.startswith("src/accessions.") or
                    name.startswith("candidates/") and Path(name).parts[1] in genera):
                continue
            require(row["sha256"] and file_digest(payload, name) == row["sha256"], MISMATCH)
            file_digest(stage, name)
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((payload / name).read_bytes())
        if request:
            _verify(stage, base, info, request, env, sources[0], original, load_candidate(stage, genus), files)
        else:
            from .start_revision import verify_replacement
            for source in existing:
                verify_replacement(stage, base, source, names)
