"""Permit one new non-ICTV entry only for a matching manual no-hit release."""

import csv
import io
import json
from pathlib import PurePosixPath

from .candidate_actions import ICTV_TABLE, file_digest, git
from .candidate_artifacts import annotation_request_path, require
from .candidate_state import review_key, sha
from .config import GROUPS
from .metadata import accession_filename
from .no_hit_review import split_target
from .registry import parse
from .repository import Repository
from .species_numbering import committed_names, named_species, verify_number


def _check_trigger(repo, env, genus, decision):
    message = "The new species does not match the initiating review request"
    request = f".github/requests/curation/{genus}/{decision.get('request_id')}.json"
    require(env.get("GITHUB_EVENT_NAME") == "push" and annotation_request_path(request)
            and git(repo, "ls-tree", env["GITHUB_SHA"], "--", request), message)
    submitted = json.loads(git(repo, "show", env["GITHUB_SHA"] + ":" + request))
    require(submitted.get("genus") == genus and all(submitted.get(k) == decision.get(k)
            for k in ("request_id", "expected_state_sha256", "review_id", "species", "action", "monitor")), message)


def verify_addition(repo, base, names, payload, run_context):
    message = "Unauthorized ICTV change. Expected one new candidate species from an open no-hit review"

    def read(path):
        require(path in names and file_digest(payload, path) is not None, message)
        return (payload / path).read_bytes()

    def original(path):
        require(git(repo, "ls-tree", base, "--", path), message)
        return git(repo, "show", base + ":" + path)

    databases = [PurePosixPath(name) for name in names if name.startswith("src/db_")]
    require(len(databases) == 1, message)
    path = databases[0]
    genus = path.parts[1].removeprefix("db_").split("-")[0]
    prefix = f"candidates/{genus}/"
    require(genus in GROUPS and {prefix + "state.json", "src/accessions.json"} <= set(names), message)
    ledger = prefix + "review.json"
    prior = json.loads(original(ledger))
    updated = json.loads(read(ledger))
    decisions = updated.get("decisions", [])
    require(decisions and decisions[:-1] == prior.get("decisions", []), message)
    decision = decisions[-1]
    key = decision.get("review_id")
    old = prior["records"].get(key, {})
    new = updated["records"].get(key, {})
    require(decision.get("action") == "release" and old.get("status") == "open"
            and old.get("reasons") == ["no_hit"] and "orf1" in old["kinds"]
            and new == dict(old, status="validated", resolution=decision), message)
    require(decision.get("expected_state_sha256") == sha(original(prefix + "state.json")), message)
    if run_context is not None:
        _check_trigger(repo, run_context, genus, decision)

    group, species, host = split_target(genus, decision["species"])
    acc = old["accession"]
    filename = accession_filename(Repository(repo), acc, host)
    require(path.parts == ("src", f"db_{genus}-{group}", species, filename)
            and git(repo, "ls-tree", base, "--", str(path.parent.parent)).startswith(b"040000 tree ")
            and not git(repo, "ls-tree", base, "--", str(path.parent)), message)
    raw = read(str(path))
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == 2 and raw == f">{acc}\n{lines[1]}\n".encode()
            and sha(lines[1].encode()) == old["sequence_sha256"] and review_key(acc, lines[1]) == key, message)
    entry = parse(read("src/accessions.tsv")).get(acc)
    require(entry and entry.status == "integrated" and entry.reason == "manual_release"
            and entry.source == "candidate_review", message)
    table = original(ICTV_TABLE)
    require(all(not row or row[0].strip().casefold() != species.casefold()
                for row in csv.reader(io.StringIO(table.decode("utf-8-sig")))), message)
    separator = b"\n" if table and not table.endswith(b"\n") else b""
    require(read(ICTV_TABLE) == table + separator + f"{species},FALSE\n".encode(), message)
