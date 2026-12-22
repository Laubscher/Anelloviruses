"""Run a bounded identity request and persist only its verified identity files."""

import json
import os
from pathlib import Path
import re
import shutil
import sys
from tempfile import TemporaryDirectory

from scanellome_db.candidate_actions import SHA, file_digest, git, require_request_changes
from scanellome_db.candidate_artifacts import REPOSITORY, require
from scanellome_db.config import GROUPS, select_genera
from scanellome_db.identity_store import verify_delta

REQUEST = ".github/requests/identity-pairs.json"
BRANCH = "refs/heads/dev"
WORKFLOW_REF = f"{REPOSITORY}/.github/workflows/identity-pairs.yml@{BRANCH}"


def _request(repo, env, base):
    origin = env["GITHUB_SHA"]
    require(env["GITHUB_REPOSITORY"] == REPOSITORY and env["GITHUB_REF"] == BRANCH
            and env.get("GITHUB_WORKFLOW_REF") == WORKFLOW_REF
            and SHA.fullmatch(base) and SHA.fullmatch(origin), "Expected an identity request on dev")
    git(repo, "merge-base", "--is-ancestor", origin, base)
    event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
    if env["GITHUB_EVENT_NAME"] == "workflow_dispatch":
        data = event.get("inputs")
    else:
        require(env["GITHUB_EVENT_NAME"] == "push" and event.get("after") == origin
                and event.get("ref") == BRANCH, "Unexpected identity request event")
        # A newer request may already be in the checkout by the time this run starts.
        entry = git(repo, "ls-tree", "-l", origin, "--", REQUEST).split()
        require(len(entry) == 5 and entry[:2] == [b"100644", b"blob"] and int(entry[3]) <= 4096,
                "Expected a small, regular identity request at the triggering commit")
        data = json.loads(git(repo, "show", origin + ":" + REQUEST))
        require(isinstance(data, dict) and isinstance(data.get("request_id"), str)
                and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", data.pop("request_id")),
                "Set a new request_id for each batch")
    require(isinstance(data, dict) and set(data) <= {"genus", "group", "scope", "max_pairs"}
            and isinstance(data.get("genus"), str), "Invalid identity request fields")
    genera = select_genera([data["genus"].strip()], include_unclassified=False)
    require(len(genera) == 1 and genera[0] in GROUPS, "Choose alpha, beta or gamma")
    group, scope = data.get("group", ""), data.get("scope", "representatives")
    require(isinstance(group, str) and re.fullmatch(r"[A-Za-z0-9]{0,12}", group.strip())
            and group.strip().upper() not in {"NA", "UNKNOWN", "UNCLASSIFIED"}
            and scope in ("representatives", "all"),
            "Select one named group or leave it blank. Scope must be representatives or all.")
    limit = str(data.get("max_pairs", 10000))
    require(re.fullmatch("[1-9][0-9]{0,5}", limit) and int(limit) <= 250000,
            "max_pairs must be an integer from 1 to 250000")
    return dict(genus=genera[0], group=group.strip(), scope=scope, max_pairs=int(limit))


def _changes(repo, base):
    changed = git(repo, "diff", "--no-renames", "--name-only", "-z", base, "--")
    new = git(repo, "ls-files", "--others", "--exclude-standard", "-z")
    return sorted({path.decode() for path in (changed + new).split(b"\0") if path})


def _validate(repo, base, genus, names, payload):
    allowed = re.compile(r"identities/" + re.escape(genus) + r"/(?:index\.json|records\.tsv|pairs-[0-9]{5}\.tsv)")
    require(names and all(allowed.fullmatch(name) for name in names), "Unexpected identity change")
    hashes = {name: file_digest(payload, name) for name in names}
    verify_delta(repo, base, names, payload)
    return hashes


def _context(env, base, request):
    return dict(base=base, request=request, origin=env["GITHUB_SHA"], run=env["GITHUB_RUN_ID"])


def _summary(env, request, result, changed):
    with Path(env["GITHUB_STEP_SUMMARY"]).open("a") as stream:
        print(f"### {request['genus']} / {request['group'] or 'each named group separately'} / "
              f"{request['scope']}\n", file=stream)
        print("Only pairs within the same named group are eligible. Records with n/a are omitted.\n", file=stream)
        print(f"Computed {result['computed']} new pairs. Reused {result['reused']}. "
              f"Remaining in scope: {result['remaining']}. Skipped records: {result['skipped']}.\n", file=stream)
        print(f"Stored pairs: {result['pair_count']}. Open `index.html` in the identity-view artifact.\n", file=stream)
        if result.get("report_parts", 1) > 1:
            print(f"Report parts: {result['report_parts']}. Continue with `index-002.html` and "
                  "the following numbered HTML and TSV files.\n", file=stream)
        if not changed:
            print("No identity files changed. No commit is needed.", file=stream)
        if result["remaining"]:
            print("After this run succeeds, submit the same selection again on dev "
                  "to continue with missing pairs. For a JSON request, change request_id.", file=stream)


def calculate(repo, env):
    from scanellome_db.identity_fill import fill

    base = git(repo, "rev-parse", "HEAD").decode().strip()
    request = _request(repo, env, base)
    require(not _changes(repo, base), "Expected a clean calculation checkout")
    temp = Path(env["RUNNER_TEMP"]).resolve()
    require(not temp.is_relative_to(repo), "The artifact folder must be outside the checkout")
    output = temp / "identity-view"
    result = fill(repo, output=output, **request)
    parts = result.get("report_parts", 1)
    require(type(parts) is int and parts > 0, "Invalid report parts")
    expected = {"summary.json", "index.html", "pairs.tsv"}
    for i in range(2, parts + 1):
        expected.update((f"index-{i:03d}.html", f"pairs-{i:03d}.tsv"))
    require({path.name for path in output.iterdir()} == expected, "Unexpected identity report files")
    for name in expected:
        path = output / name
        require(not path.is_symlink() and path.is_file() and path.resolve() == path, "Unsafe identity report")
    names = _changes(repo, base)
    if names:
        changes = _validate(repo, base, request["genus"], names, repo)
        payload = temp / "identity-delta"
        payload.mkdir()
        for name, checksum in changes.items():
            if checksum is not None:
                target = payload / name
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(repo / name, target)
                require(file_digest(payload, name) == checksum, "Identity file changed during transfer")
        manifest = dict(context=_context(env, base, request), changes=changes)
        (payload / "manifest.json").write_text(json.dumps(manifest, sort_keys=True))
    _summary(env, request, result, bool(names))
    with Path(env["GITHUB_OUTPUT"]).open("a") as stream:
        print(f"base_sha={base}\nchanged={str(bool(names)).lower()}", file=stream)


def _commit(repo, base, genus, payload, changes):
    """Construct the commit from an isolated Git index without replacing checkout files."""
    with TemporaryDirectory(prefix="identity-index-") as temp:
        index = Path(temp) / "index"
        git(repo, "read-tree", base, index=index)
        entries = []
        for name, checksum in changes.items():
            require(file_digest(payload, name) == checksum, "Changed identity payload")
            if checksum is None:
                entries.append(f"0 {'0' * 40}\t{name}\0")
            else:
                blob = git(repo, "hash-object", "-w", "--stdin", data=(payload / name).read_bytes())
                entries.append(f"100644 {blob.decode().strip()}\t{name}\0")
        git(repo, "update-index", "-z", "--index-info", data="".join(entries).encode(), index=index)
        staged = git(repo, "diff", "--cached", "--no-renames", "--name-only", "-z", base, index=index)
        require({key.decode() for key in staged.split(b"\0") if key} == set(changes),
                "Unexpected staged identity changes")
        tree = git(repo, "write-tree", index=index).decode().strip()
        return git(repo, "-c", "user.name=github-actions[bot]", "-c",
                   "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                   "commit-tree", tree, "-p", base,
                   data=f"Fill missing identity pairs for {genus}\n".encode()).decode().strip()


def persist(repo, env):
    base = git(repo, "rev-parse", "HEAD").decode().strip()
    request = _request(repo, env, base)
    payload = Path(env["RUNNER_TEMP"]) / "identity-delta"
    require(file_digest(payload, "manifest.json"), "Missing identity manifest")
    manifest = json.loads((payload / "manifest.json").read_bytes())
    require(manifest.get("context") == _context(env, base, request), "Unexpected identity run or baseline")
    changes = manifest["changes"]
    require(isinstance(changes, dict) and
            _validate(repo, base, request["genus"], sorted(changes), payload) == changes,
            "Invalid identity file checksums")
    token = env.get("GH_TOKEN", "")
    remote = git(repo, "remote", "get-url", "origin").decode().strip()
    require(token and remote.rstrip("/").removesuffix(".git") == "https://github.com/" + REPOSITORY,
            "Expected the official repository and a write token")
    git(repo, "fetch", "origin", BRANCH, token=token)
    tip = git(repo, "rev-parse", "FETCH_HEAD").decode().strip()
    require(SHA.fullmatch(tip), "Cannot verify the latest dev commit")
    # Queued requests may advance dev. All calculation inputs must stay identical.
    require_request_changes(repo, base, tip)
    source = _commit(repo, tip, request["genus"], payload, changes)
    git(repo, "push", "--porcelain", "origin", f"{source}:{BRANCH}", token=token)
    with Path(env["GITHUB_STEP_SUMMARY"]).open("a") as stream:
        print(f"Committed identity files to dev at `{source}`.", file=stream)


if __name__ == "__main__":
    if sys.argv[1:] == ["calculate"]:
        calculate(Path.cwd(), os.environ)
    elif sys.argv[1:] == ["persist"]:
        persist(Path(os.environ["GITHUB_WORKSPACE"]) / "source", os.environ)
    else:
        raise SystemExit("Expected calculate or persist")
