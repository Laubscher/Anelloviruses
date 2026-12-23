"""GitHub Actions coordination for persistent candidate processing."""

import argparse
import base64
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import subprocess
import tempfile

from .candidate_artifacts import ArtifactError, GitHub, REPOSITORY, WORKFLOW, annotation_request_path, queued_request_path, require
from .config import GENERA

PRODUCER = "candidate-producer.json"
SCHEMA = "scanellome-candidate-producer-v1"
SHA = re.compile(r"[0-9a-f]{40}")
ICTV_TABLE = "src/lookUpTable/ICTV.csv"
METADATA_ERROR = "Candidate metadata verification failed. Inspect cycle.json before retrying."
REVIEW_REQUESTS = frozenset({"recheck", "accept_review", "review_batch"})


def git_environment(token="", index=None):
    env = {k: v for k, v in os.environ.items()
           if not k.startswith("GIT_") and k not in {"GH_TOKEN", "GITHUB_TOKEN", "NCBI_API_KEY"}}
    env.update(GIT_TERMINAL_PROMPT="0", GIT_OPTIONAL_LOCKS="0")
    if index is not None:
        env["GIT_INDEX_FILE"] = str(index)
    if token:
        value = base64.b64encode(("x-access-token:" + token).encode()).decode()
        env.update(GIT_CONFIG_COUNT="1", GIT_CONFIG_KEY_0="http.https://github.com/.extraheader",
                   GIT_CONFIG_VALUE_0="AUTHORIZATION: basic " + value)
    return env


def git(repo, *args, data=None, token="", index=None):
    result = subprocess.run(["git", "-C", str(repo), *args], input=data,
                            capture_output=True, env=git_environment(token, index))
    if result.returncode:
        raise RuntimeError("Git operation failed: " + " ".join(args[:2]))
    return result.stdout


def _pushed_paths(repo, env):
    event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
    head, before = env.get("GITHUB_SHA", ""), event.get("before", "")
    require(SHA.fullmatch(head) and SHA.fullmatch(before) and event.get("after") == head,
            "Unexpected request revision")
    git(repo, "merge-base", "--is-ancestor", head, "HEAD")
    changed = git(repo, "diff", "--no-renames", "--name-only", "-z", before, head, "--", ".github/requests")
    return head, before, [p.decode() for p in changed.split(b"\0") if p]


def pushed_input(env):
    """Read the request from the push range, even when dev has moved on."""
    head, before, names = _pushed_paths(".", env)
    paths = [p for p in names if p.startswith(".github/requests/curation/")]
    legacy = ".github/requests/beta-gamma.txt"
    if not paths:
        require(legacy in names, "Missing processing request")
        return None, git(".", "show", head + ":" + legacy)
    require(len(paths) == 1 and legacy not in names and annotation_request_path(paths[0]),
            "Commit one candidate review request at a time")
    name, = paths
    path = Path(name)
    require(not git(".", "ls-tree", before, "--", name) and path.is_file() and not path.is_symlink()
            and path.stat().st_size <= 65536, "Expected a new regular review request")
    data = git(".", "show", head + ":" + name)
    require(file_digest(".", name) == hashlib.sha256(data).hexdigest(), "Review request changed after submission")
    request = json.loads(data)
    require(isinstance(request, dict) and isinstance(request.get("action"), str),
            "Invalid candidate review request")
    if "monitor" in request:
        require(request["action"] in {"accept_review", "release"} and request["monitor"] is True,
                "Monitoring requires an explicit validation")
        if request["action"] == "release":
            require(isinstance(request.get("review_id"), str) and re.fullmatch("[a-f0-9]{64}", request["review_id"])
                    and isinstance(request.get("species"), str) and request["species"].strip(),
                    "Choose one assignment to monitor")
    if request["action"] in REVIEW_REQUESTS or "monitor" in request:
        require(env.get("GITHUB_EVENT_NAME") == "push"
                and git(".", "show", "-s", "--format=%P", head).decode().strip() == before
                and git(".", "diff", "--no-renames", "--name-status", "-z", before, head)
                == b"A\0" + name.encode() + b"\0"
                and git(".", "ls-tree", head, "--", name).startswith(b"100644 blob "),
                "Submit one review request in a separate push")
    return path, data


def checked_request(request, path, origin):
    digest = file_digest(".", f"candidates/{path.parent.name}/state.json")
    if digest and digest == request.get("expected_state_sha256"):
        return request
    if (digest and request.get("action") in {"recheck", "release"} and request.get("genus") == path.parent.name
            and request.get("request_id") == path.stem):
        from .queued_recheck import current_request
        base = git(".", "rev-parse", "HEAD").decode().strip()
        return current_request(".", request, origin, base, digest)
    raise ArtifactError("Candidate changed. Reload Review or the candidate tree and submit a new request.")


def processing_guard(api, run_id, attempt):
    current = api.get(f"/actions/runs/{run_id}")
    require(current.get("id") == run_id and current.get("run_attempt") == attempt,
            "Processing run identity changed")
    require(current.get("repository", {}).get("full_name") == REPOSITORY
            and current.get("head_repository", {}).get("full_name") == REPOSITORY
            and current.get("head_branch") == "dev"
            and current.get("event") in {"push", "workflow_dispatch"}
            and current.get("path", "").split("@", 1)[0] == WORKFLOW,
            "Processing is restricted to the trusted dev workflow")
    if current["event"] == "push":
        require(current.get("head_sha") == os.getenv("GITHUB_SHA"), "Processing revision changed")
        path, data = pushed_input(os.environ)
        if path is not None:
            request = json.loads(data)
            effective = checked_request(request, path, current["head_sha"])
            if effective != request:
                notice = "Queued request verified on the current candidate. Selected records are unchanged."
                print(notice)
                if os.getenv("GITHUB_STEP_SUMMARY"):
                    with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as stream:
                        stream.write(notice + "\n")
    # The shared Actions queue already granted this run its turn.
    return dict(ready=True, status="ready", source_run_id=run_id, run_attempt=attempt)


def allowed_path(name, *, adding_species=False):
    if not isinstance(name, str) or "\\" in name:
        return False
    path = PurePosixPath(name)
    if path.is_absolute() or str(path) != name or ".." in path.parts:
        return False
    if name.startswith("mirror/"):
        from .screening.survey_registry import PATH, fasta_paths
        return not adding_species and name in fasta_paths() | {PATH}
    if name in {"src/accessions.tsv", "src/accessions.json"}:
        return True
    parts = path.parts
    if len(parts) == 3 and parts[0] == "identities":
        return (not adding_species and parts[1] in GENERA.values()
                and (parts[2] in {"index.json", "records.tsv"}
                     or bool(re.fullmatch(r"pairs-[0-9]{5}\.tsv", parts[2]))))
    if len(parts) == 4 and parts[0] == "src" and parts[1].startswith("db_"):
        genera = [g for g in GENERA.values() if parts[1] == "db_" + g or parts[1].startswith("db_" + g + "-")]
        if len(genera) != 1 or not re.fullmatch(r"[A-Za-z0-9_.-]+\.fasta", parts[3]):
            return False
        genus, = genera
        if parts[2].startswith((genus + "-", genus + "_")):
            return True
        # Only a verified no-hit addition may create an Unclassified folder.
        from .species_numbering import provisional_label
        return adding_species and provisional_label(genus, parts[1].removeprefix("db_" + genus + "-"), parts[2])
    if len(parts) >= 3 and parts[:2] == ("candidates", "Unclassified"):
        return (len(parts) == 3 and parts[2] in {"review.json", "review.tsv", "samples.json"}
                or len(parts) == 4 and parts[2] == "sequences" and bool(re.fullmatch(r"[0-9a-f]{64}\.fasta", parts[3])))
    if len(parts) < 3 or parts[0] != "candidates" or parts[1] not in GENERA.values():
        return False
    return (len(parts) == 3 and parts[2] in {"state.json", "representatives.fasta", "all_sequences.fasta", "tree_snapshot.json", "review.json", "review.tsv", "members.json", "annotations.json", "samples.json"}
            or len(parts) == 4 and parts[2] == "sequences" and bool(re.fullmatch(r"[0-9a-f]{64}\.fasta", parts[3])))


def _candidate_file(repo, name):
    path = Path(repo) / name
    require(not any(p.is_symlink() for p in (path, *path.parents)), "Candidate paths cannot contain symlinks")
    if not path.exists():
        return None
    require(path.is_file(), "Candidate path is not a regular file")
    return path


def file_digest(repo, name):
    path = _candidate_file(repo, name)
    return hashlib.sha256(path.read_bytes()).hexdigest() if path else None


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2)
        stream.write("\n")
    temporary.replace(path)


def require_finalized(repo):
    repo = Path(repo)
    pending = [repo / "src" / name for name in (".update2026-application.json", ".scanellome-merge.json")]
    pending += list((repo / "candidates/.transactions").glob("*.json"))
    require(not any(os.path.lexists(path) for path in pending), "An application, merge or candidate journal is unfinished")


def _identity_request(repo, mode, env, push):
    """Recheck the original GitHub event in the writer, independently of the artifact."""
    error = "Identity exports require an update or representatives request"
    require(mode in ("update", "representatives"), error)
    if env is None:
        require(not push, error)
        return
    require(env.get("GITHUB_EVENT_PATH") and env.get("GITHUB_WORKFLOW_REF")
            == f"{REPOSITORY}/{WORKFLOW}@refs/heads/dev", error)
    if env.get("GITHUB_EVENT_NAME") == "workflow_dispatch":
        inputs = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes()).get("inputs", {})
        require(isinstance(inputs, dict) and inputs.get("mode") == mode, error)
        if inputs.get("version"):
            from .metadata import version
            require(version(inputs["version"])[:2] >= (2026, 2), error)
    else:
        require(env.get("GITHUB_EVENT_NAME") == "push", error)
        head, _, paths = _pushed_paths(repo, env)
        legacy = ".github/requests/beta-gamma.txt"
        require(legacy in paths and not any(p.startswith(".github/requests/curation/") for p in paths), error)
        words = git(repo, "show", head + ":" + legacy).decode().split()
        require(len(words) >= 2 and ("update" if words[0] == "review" else words[0]) == mode, error)


def _identity_payload(payload, changes):
    """Bind the sparse artifact to the declared writes. A deleted page has no payload."""
    root = payload / "identities"
    expected = {row["path"] for row in changes
                if row["path"].startswith("identities/") and row.get("sha256") is not None}
    require(not any(p.is_symlink() for p in (root, *root.parents)), "Unexpected identity symlink")
    found = set()
    if root.exists():
        require(root.is_dir(), "Invalid identity directory")
        for directory in root.iterdir():
            require(not directory.is_symlink() and directory.is_dir() and directory.name in GENERA.values(),
                    "Unexpected identity directory")
            for item in directory.iterdir():
                require(not item.is_symlink() and item.is_file(), "Unexpected identity file")
                found.add(item.relative_to(payload).as_posix())
    require(found == expected, "Identity payload does not match the declared writes and deletions")


def _check_downloads(repo, base, payload, names):
    """Link newly written digest-only FASTAs to an in-scope review in the same delta."""
    from .candidate_fasta import check_fasta_scope
    from .mirror_catalog import require_publishable

    downloads, referenced = set(), set()
    changed = set(names)
    for name in names:
        if not name.endswith((".fasta", "/review.json")):
            continue
        path = _candidate_file(payload, name)
        if path is None:
            continue
        if path.suffix == ".fasta":
            check_fasta_scope(path.read_bytes())
            if path.parent.name == "sequences":
                downloads.add((path.parent.parent, "sequences/" + path.name))
            continue
        review = json.loads(path.read_bytes())
        if "records" in review:
            entries = review["records"].values()
            # The internal Unclassified ledger predates isolation. Only a row and
            # its download left untouched since the trusted base can be retained.
            if name == "candidates/Unclassified/review.json" and git(
                    repo, "ls-tree", base, "--", name).startswith(b"100644 blob "):
                old = json.loads(git(repo, "show", base + ":" + name)).get("records", {})
                entries = [row for key, row in review["records"].items()
                           if old.get(key) != row or "candidates/Unclassified/" + row["sequence_file"] in changed]
            require_publishable(row["accession"] for row in entries)
            from .candidate_state import metadata_only
            for key, row in review["records"].items():
                if row.get("metadata_only") or not row.get("sequence_file"):
                    require(metadata_only(key, row), "Invalid metadata-only download")
            referenced.update((path.parent, row["sequence_file"]) for row in entries if row["sequence_file"])
        else:
            # Older records were keyed by accession and stored the digest directly.
            require_publishable(review)
            referenced.update((path.parent, "sequences/" + row["sequence"] + ".fasta") for row in review.values())
    require(downloads <= referenced, "Unreferenced candidate review download")


def check_delta(repo, base, names, payload, run_context=None, *, identity_mode=None, push=False):
    adding_species = isinstance(names, list) and ICTV_TABLE in names
    require(isinstance(names, list) and len(names) == len(set(names))
            and all(allowed_path(p, adding_species=adding_species) or p == ICTV_TABLE for p in names),
            "Unauthorized candidate commit path")
    mirror = [name for name in names if name.startswith("mirror/")]
    if mirror:
        from .screening.survey_registry import verify_delta
        require(identity_mode == "update" and not adding_species, "Unexpected survey registry write")
        _identity_request(repo, identity_mode, run_context, push)
        verify_delta(repo, base, mirror, payload)
    _check_downloads(repo, base, payload, [name for name in names if not name.startswith("mirror/")])
    if adding_species:
        from .candidate_assignment import verify_addition
        verify_addition(Path(repo), base, names, Path(payload), run_context)
    identities = [name for name in names if name.startswith("identities/")]
    if identities:
        _identity_request(repo, identity_mode, run_context, push)
        for name in identities:
            path = Path(payload) / name
            require(not any(p.is_symlink() for p in (path, *path.parents)), "Unexpected identity symlink")
            if path.exists():
                require(path.is_file() and not path.stat().st_mode & 0o111, "Invalid identity data file")
            else:
                require(path.name.startswith("pairs-"), "Only obsolete identity pages may be deleted")
        from .identity_store import verify_delta
        verify_delta(Path(repo), base, names, Path(payload))


def prepare_producer(repo, output, summary, *, base_sha, origin_sha, run_id, run_attempt,
                     identity_mode=None, run_context=None):
    require_finalized(repo)
    # A per-genus failure can leave other exports usable. The final fingerprint
    # check covers the entire batch, including exports already marked ready.
    require("metadata_error" not in summary, METADATA_ERROR)
    require(SHA.fullmatch(base_sha) and SHA.fullmatch(origin_sha), "Invalid producer revision")
    names = summary.get("changed_files", [])
    check_delta(repo, base_sha, names, repo, run_context if identity_mode in ("update", "representatives") else None,
                identity_mode=identity_mode)
    info = dict(schema=SCHEMA, status="prepared", cycle_status=summary["status"],
                run_id=run_id, run_attempt=run_attempt, origin_sha=origin_sha, base_sha=base_sha,
                source_sha=None, changes=[dict(path=name, sha256=file_digest(repo, name)) for name in names])
    selected = {row.get("genus") for row in summary.get("exports", [])}
    identities = {PurePosixPath(name).parts[1] for name in names if name.startswith("identities/")}
    if identities or any(name.startswith("mirror/") for name in names):
        info["identity_mode"] = identity_mode
        selected.update(identities)
    selected.update(PurePosixPath(name).parts[1] for name in names
                    if name.startswith("candidates/") and name.endswith("/state.json"))
    info["genera"] = sorted(genus for genus in selected if genus in GENERA.values()
                            and file_digest(repo, "candidates/" + genus + "/state.json") is not None)
    for row in info["changes"]:
        if row["path"].startswith("identities/"):
            require(file_digest(Path(output) / "commit-files", row["path"]) is None,
                    "Unexpected identity export in the processing artifact")
        if row["sha256"] is not None:
            target = Path(output) / "commit-files" / row["path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as stream:
                stream.write((Path(repo) / row["path"]).read_bytes())
            require(hashlib.sha256(target.read_bytes()).hexdigest() == row["sha256"], "Candidate payload changed while preparing artifact")
    write_json(Path(output) / PRODUCER, info)
    return info


def restore_changes(repo, output, info, *, run_context=None, push=False):
    """Restore a verified payload onto its exact pristine baseline paths only."""
    names = [row["path"] for row in info["changes"]]
    if ICTV_TABLE in names:
        require(all(row["sha256"] is not None for row in info["changes"]),
                "A new species cannot delete any candidate data")
    payload = Path(output) / "commit-files"
    require(all("sha256" in row for row in info["changes"]), "Missing candidate file digest")
    _identity_payload(payload, info["changes"])
    check_delta(repo, info["base_sha"], names, payload, run_context,
                identity_mode=info.get("identity_mode"), push=push)
    from .review_edit_authority import verify_database_edits
    request = verify_database_edits(repo, info, Path(output) / "commit-files", run_context, push)
    planned = []
    for row in info["changes"]:
        name = row["path"]
        entry = git(repo, "ls-tree", info["base_sha"], "--", name)
        before = hashlib.sha256(git(repo, "show", info["base_sha"] + ":" + name)).hexdigest() if entry else None
        require(file_digest(repo, name) == before, "Candidate destination differs from its baseline")
        raw = None
        require(file_digest(payload, name) == row["sha256"], "Candidate commit payload checksum mismatch")
        if row["sha256"] is not None:
            raw = (payload / name).read_bytes()
        planned.append((Path(repo) / name, raw))
    from .core import atomic_bytes
    for target, raw in planned:
        if raw is None:
            target.unlink()
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            atomic_bytes(target, raw)
    return request


def _ignore_scope(genus, version):
    return dict(schema="scanellome-ignored-reviews-v1", genus=genus, target_version=version)


def ignored_accessions(saved, genus, version):
    """Validate the saved ignore list against the exact candidate being processed."""
    scope = _ignore_scope(genus, version)
    require(isinstance(saved, dict) and set(saved) == {*scope, "ignored"}
            and all(saved[k] == v for k, v in scope.items()), "Ignored reviews have a different scope")
    prior = saved["ignored"]
    require(isinstance(prior, list) and all(isinstance(a, str)
            and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,95}", a) for a in prior)
            and len(set(prior)) == len(prior), "Invalid ignored reviews")
    return prior


def _stage_candidate_exports(repo, index, parent, names):
    """Derive release-ready copies from the staged blobs, never from artifact paths."""
    from .candidate_fasta import export_changes

    def baseline(name):
        entry = git(repo, "ls-tree", parent, "--", name)
        if not entry:
            return None
        require(entry.startswith(b"100644 blob "), "Expected a regular candidate file")
        return git(repo, "show", parent + ":" + name)

    derived = []
    for genus in GENERA.values():
        meta, fasta = (f"candidates/{genus}/{f}" for f in ("state.json", "representatives.fasta"))
        if meta not in names and fasta not in names:
            continue
        record = git(repo, "ls-files", "--stage", "--", fasta, index=index)
        if not record and fasta not in names:
            continue  # A ledger without a representative export has no downloadable FASTA.
        require(record.startswith(b"100644 "), "Expected staged candidate representatives")
        state = json.loads(git(repo, "show", ":" + meta, index=index))
        data = git(repo, "show", ":" + fasta, index=index)
        old = baseline(meta)
        changes = export_changes(genus, state, data, json.loads(old) if old else None, baseline)
        for name, content in changes.items():
            if content is None:
                git(repo, "update-index", "--force-remove", "--", name, index=index)
                digest = None
            else:
                oid = record.split()[1].decode()
                git(repo, "update-index", "--add", "--cacheinfo", "100644", oid, name, index=index)
                digest = state["representatives_sha256"]
            derived.append(dict(path=name, sha256=digest))
    return derived


def _stage_review_ignores(repo, index, parent, request):
    """Derive the shared list from the verified batch and the actual commit parent, never the artifact."""
    if not request or request["action"] != "review_batch" or not request.get("ignore_accessions"):
        return None
    genus = request["genus"]
    state = git(repo, "show", f"{parent}:candidates/{genus}/state.json")
    require(hashlib.sha256(state).hexdigest() == request["expected_state_sha256"],
            "Candidate changed before applying ignored reviews")
    version = json.loads(state)["target_version"]
    name = f".github/requests/review-ignored/{genus}/{version}.json"
    require(queued_request_path(name), "Invalid candidate version for ignored reviews")
    entry = git(repo, "ls-tree", parent, "--", name)
    prior = []
    if entry:
        ref = parent + ":" + name
        require(entry.startswith(b"100644 blob ") and int(git(repo, "cat-file", "-s", ref)) <= 1024 * 1024,
                "Unsupported ignored review file")
        prior = ignored_accessions(json.loads(git(repo, "show", ref)), genus, version)
    merged = set(prior).union(request["ignore_accessions"])
    if len(merged) == len(prior):
        return None
    raw = (json.dumps(dict(_ignore_scope(genus, version), ignored=sorted(merged)), indent=2) + "\n").encode()
    require(len(raw) <= 1024 * 1024, "Ignored reviews exceed the shared list limit")
    oid = git(repo, "hash-object", "-w", "--stdin", data=raw).decode().strip()
    git(repo, "update-index", "--add", "--cacheinfo", "100644", oid, name, index=index)
    return dict(path=name, sha256=hashlib.sha256(raw).hexdigest())


def require_request_changes(repo, base, parent):
    if parent == base:
        return
    git(repo, "merge-base", "--is-ancestor", base, parent)
    changed = git(repo, "diff", "--name-status", "--no-renames", "-z", base, parent).split(b"\0")
    require(changed[-1:] == [b""] and len(changed[:-1]) % 2 == 0,
            "Cannot verify candidate persistence parent")
    pairs = list(zip(changed[:-1:2], changed[1:-1:2]))
    require(pairs and all(status in {b"A", b"M"} and queued_request_path(name.decode())
                          for status, name in pairs),
            "Dev changed beyond annotation requests; retry against the latest candidate state")
    for _, name in pairs:
        entry = git(repo, "ls-tree", "-z", parent, "--", name.decode()).rstrip(b"\0")
        parts = entry.partition(b"\t")
        require(parts[1] and parts[2] == name and parts[0].split()[:2] in
                ([b"100644", b"blob"], [b"100755", b"blob"]),
                "Annotation request is not a regular committed file")


def producer_message(info, attempt):
    return (f"Update persistent candidates\n\nProducer-Run: {info['run_id']}\n"
            f"Producer-Attempt: {attempt}\nProducer-Origin: {info['origin_sha']}\n")


def persistence_parent(repo, info, *, token):
    """Recover only this run's own commit, with request-only changes on either side."""
    git(repo, "fetch", "origin", "refs/heads/dev:refs/remotes/origin/dev", token=token)
    tip = git(repo, "rev-parse", "origin/dev").decode().strip()
    base = info["base_sha"]
    if tip != base and info["changes"]:
        commits = git(repo, "log", "--first-parent", "--format=%H", "-2",
                      f"--grep=^Producer-Run: {info['run_id']}$", f"{base}..{tip}").decode().splitlines()
        if commits:
            require(len(commits) == 1, "Multiple candidate commits for this run")
            source = commits[0]
            parents = git(repo, "show", "-s", "--format=%P", source).decode().split()
            message = git(repo, "show", "-s", "--format=%B", source).decode().rstrip("\n")
            match = re.search(r"^Producer-Attempt: ([1-9][0-9]*)$", message, re.M)
            require(len(parents) == 1 and match, "Invalid previous candidate commit")
            attempt = int(match[1])
            require(info.get("prepared_attempt", info["run_attempt"]) <= attempt <= info["run_attempt"]
                    and message == producer_message(info, attempt).rstrip("\n"),
                    "Previous candidate commit does not match this run")
            require_request_changes(repo, base, parents[0])
            require_request_changes(repo, source, tip)
            return parents[0], source, attempt
    require_request_changes(repo, base, tip)
    return tip, None, None


def bind_to_run(info, env):
    current = int(env["GITHUB_RUN_ATTEMPT"])
    prepared = info.get("run_attempt")
    require(env["GITHUB_REPOSITORY"] == REPOSITORY and env["GITHUB_REF"] == "refs/heads/dev"
            and info.get("origin_sha") == env["GITHUB_SHA"]
            and type(info.get("run_id")) is int and info["run_id"] == int(env["GITHUB_RUN_ID"])
            and type(prepared) is int and 0 < prepared <= current
            and "prepared_attempt" not in info and "commit_attempt" not in info,
            "Prepared artifact does not belong to this dev run or attempt")
    if prepared != current:
        info.update(prepared_attempt=prepared, run_attempt=current)


def push_candidate(repo, source, *, token):
    result = subprocess.run(
        ["git", "-C", str(repo), "push", "--porcelain", "origin", f"{source}:refs/heads/dev"],
        capture_output=True, env=git_environment(token),
    )
    if not result.returncode:
        return True
    if b"[rejected]" in result.stdout and any(
        reason in result.stdout for reason in (b"(fetch first)", b"(non-fast-forward)")
    ):
        return False
    raise RuntimeError("Candidate push failed; check repository write access and branch rules")


def finalize_candidates(repo, output, *, push=False, token="", restore=False, run_context=None):
    repo, output = Path(repo).resolve(), Path(output).resolve()
    info = json.loads((output / PRODUCER).read_text())
    require(info.get("schema") == SCHEMA and info.get("status") == "prepared", "Expected a prepared candidate producer manifest")
    if run_context is not None:
        bind_to_run(info, run_context)
    require(info.get("cycle_status") in {"ready", "incomplete", "skipped"}, "Candidate cycle did not finalize")
    base, origin = info["base_sha"], info["origin_sha"]
    require(SHA.fullmatch(base) and SHA.fullmatch(origin), "Invalid producer revision")
    require(git(repo, "rev-parse", "HEAD").decode().strip() == base, "Source checkout changed during processing")
    git(repo, "merge-base", "--is-ancestor", origin, base)
    require_finalized(repo)
    changes = info["changes"]
    require(isinstance(changes, list), "Invalid changed-file manifest")
    names = [row["path"] for row in changes]
    if not restore:
        check_delta(repo, base, names, repo, run_context, identity_mode=info.get("identity_mode"), push=push)
        from .review_edit_authority import verify_database_edits
        request = verify_database_edits(repo, info, repo, run_context, push)
    recovered = None
    if push:
        require(token, "Set GH_TOKEN to persist candidates")
        remote = git(repo, "remote", "get-url", "origin").decode().strip()
        require(remote.rstrip("/").removesuffix(".git") == "https://github.com/" + REPOSITORY,
                "Candidate persistence requires the expected GitHub repository")
        parent, recovered, prior_attempt = persistence_parent(repo, info, token=token)
    else:
        parent = base
    if restore:
        request = restore_changes(repo, output, info, run_context=run_context, push=push)
    for row in changes:
        require(file_digest(repo, row["path"]) == row["sha256"], "Candidate data changed after preparation")
    source = base
    exports = []
    ignored = None
    for attempt in range(3):
        if not names:
            break
        with tempfile.TemporaryDirectory(prefix="candidate-index-") as tmp:
            index = Path(tmp) / "index"
            git(repo, "read-tree", parent, index=index)
            git(repo, "--literal-pathspecs", "add", "-A", "--", *names, index=index)
            exports = _stage_candidate_exports(repo, index, parent, names)
            ignored = _stage_review_ignores(repo, index, parent, request)
            staged = {p.decode() for p in git(repo, "diff", "--cached", "--name-only", "--no-renames", "-z", parent, index=index).split(b"\0") if p}
            derived = {row["path"] for row in exports}
            if ignored:
                derived.add(ignored["path"])
            require(derived <= staged <= set(names) | derived, "Unexpected path entered the candidate commit")
            if recovered:
                require(staged and git(repo, "write-tree", index=index) == git(repo, "rev-parse", recovered + "^{tree}"),
                        "Previous candidate commit differs from the prepared data")
                source = recovered
                if prior_attempt != info["run_attempt"]:
                    info["commit_attempt"] = prior_attempt
            elif staged:
                tree = git(repo, "write-tree", index=index).decode().strip()
                message = producer_message(info, info["run_attempt"])
                source = git(repo, "-c", "user.name=github-actions[bot]", "-c",
                             "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                             "commit-tree", tree, "-p", parent, data=message.encode()).decode().strip()
        for row in changes:
            require(file_digest(repo, row["path"]) == row["sha256"], "Candidate data changed before persistence")
        require_finalized(repo)
        if recovered or not push or source == base or push_candidate(repo, source, token=token):
            break
        require(attempt < 2, "Annotation requests kept advancing dev; retry candidate persistence")
        previous_parent = parent
        parent, recovered, prior_attempt = persistence_parent(repo, info, token=token)
        require(recovered or parent != previous_parent, "Candidate push was rejected without a new annotation request")
    changes.extend(exports)
    if ignored:
        changes.append(ignored)
    info.update(source_sha=source, commit_parent_sha=parent if source != base else base,
                status="committed" if source != base else "unchanged", persisted=push)
    write_json(output / PRODUCER, info)
    if push:
        shutil.rmtree(output / "commit-files", ignore_errors=True)
    return info


@contextmanager
def git_credentials(token):
    keys = {k for k in os.environ if k.startswith("GIT_")}
    saved = {k: os.environ[k] for k in keys}
    updated = {k: v for k, v in git_environment(token).items() if k.startswith("GIT_")}
    try:
        for key in keys:
            os.environ.pop(key, None)
        os.environ.update(updated)
        yield
    finally:
        for key in list(os.environ):
            if key.startswith("GIT_"):
                del os.environ[key]
        os.environ.update(saved)


def publish_pages(repo, bundle, *, token):
    from .candidate_pages import publish_candidates
    from .publication import GitHub as PublicationAPI

    bundle = Path(bundle)
    provenance = json.loads((bundle / "provenance.json").read_text())
    require(provenance.get("producer", {}).get("persisted") is True, "Candidate state was not persisted")
    source = provenance["source_sha"]
    require(isinstance(source, str) and SHA.fullmatch(source), "Invalid candidate source commit")
    require(token, "Set GH_TOKEN to publish candidate pages")
    with git_credentials(token):
        return publish_candidates(repo, bundle / "trees", source,
                                  api=PublicationAPI(REPOSITORY, token),
                                  genera=provenance["producer"].get("genera") or None, dry_run=False,
                                  allow_superseded=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    guard = commands.add_parser("guard")
    guard.add_argument("--run-id", type=int, required=True)
    guard.add_argument("--run-attempt", type=int, required=True)
    guard.add_argument("--out", type=Path, required=True)
    finalize = commands.add_parser("finalize")
    finalize.add_argument("--repo", type=Path, default=Path.cwd())
    finalize.add_argument("--input", type=Path, required=True)
    finalize.add_argument("--push", action="store_true")
    finalize.add_argument("--restore", action="store_true", help="Restore the artifact delta onto the exact clean source baseline")
    publish = commands.add_parser("publish-pages")
    publish.add_argument("--repo", type=Path, default=Path.cwd())
    publish.add_argument("--input", type=Path, required=True)
    args = parser.parse_args(argv)
    token = os.getenv("GH_TOKEN", "")
    if args.command == "guard":
        try:
            result = processing_guard(GitHub(token), args.run_id, args.run_attempt)
        except ArtifactError as error:
            if os.getenv("GITHUB_STEP_SUMMARY"):
                with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as stream:
                    stream.write(f"### Request not applied\n\n{error}\n")
            raise
        write_json(args.out, result)
        if os.getenv("GITHUB_OUTPUT"):
            with open(os.environ["GITHUB_OUTPUT"], "a") as stream:
                stream.write("ready=" + str(result["ready"]).lower() + "\n")
    elif args.command == "finalize":
        if not (args.input / PRODUCER).is_file():
            require(not args.push, "Missing candidate producer manifest")
            print("No candidate state changes to persist")
            return 0
        context = os.environ if args.push and os.getenv("GITHUB_ACTIONS") == "true" else None
        from .review_batch_verify import UnrequestedAdditions
        try:
            result = finalize_candidates(args.repo, args.input, push=args.push, token=token, restore=args.restore,
                                         run_context=context)
        except UnrequestedAdditions as error:
            if os.getenv("GITHUB_STEP_SUMMARY"):
                with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as stream:
                    stream.write(f"### Review not applied\n\n{error}\n")
            raise
        print("Candidate source commit: " + result["source_sha"])
    else:
        result = publish_pages(args.repo, args.input, token=token)
        if result is not None:
            print("Candidate Pages commit: " + result)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
