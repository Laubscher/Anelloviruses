"""Process one authenticated GitHub push in a clean dev checkout."""

from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re

from . import unclassified_curation as c
from .candidate_actions import _pushed_paths, git
from .candidate_state import (candidate_lease, install_candidate, json_bytes, load_candidate,
                              recover_candidates, repository, sha, snapshot_files)
from .config import GENERA, UNCLASSIFIED
from .core import atomic_bytes
from .genus_overlay import apply_overlay, overlay_samples
from .unclassified import local_reader


def refresh(repo, genus):
    """Refresh genus candidates without changing the integrated identity archive."""
    from .curation_clusters import representative_export, snapshot
    from .candidate_pages import validate_state
    from .identity_store import catalogue, read_index

    bundle = load_candidate(repo, genus)
    if not bundle or "tree_snapshot.json" not in bundle["files"]:
        raise ValueError("No candidate snapshot for " + genus)
    old = bundle["files"]
    state = bundle["state"]
    tree = {k: old[k] for k in ("all_sequences.fasta", "tree_snapshot.json")}
    tree, n = apply_overlay(repo, genus, tree, state["counts"]["tree_sequences"])
    source = overlay_samples(repo, tree, {})
    if all(tree[k] == old[k] for k in tree) and not source:
        return False
    reps = representative_export(old["representatives.fasta"], snapshot(old), tree)
    counts = dict(state["counts"], tree_sequences=n, representatives=len(snapshot(tree)["representatives"]))
    files, changed = snapshot_files(repo, genus, reps, json.loads(old["members.json"]),
                                    json.loads(old["review.json"]),
                                    {k: v for k, v in old.items() if k.startswith("sequences/")},
                                    version=state["target_version"], counts=counts,
                                    previous=bundle, samples=source, tree_files=tree)
    if not changed:
        return False
    prior = bundle["state_sha256"]
    digest = sha(files["state.json"])
    validate_state(genus, dict(files=files, state=json.loads(files["state.json"]), state_sha256=digest))
    path = repo.root / "identities" / genus / "index.json"
    if path.exists():
        index = read_index(repo.root, genus)
        if (index["state_sha256"] != prior or index["target_version"] != state["target_version"]
                or catalogue(genus, old) != catalogue(genus, files)):
            raise ValueError("Incompatible identity index for " + genus)
    install_candidate(repo, genus, files, expected_state_hash=prior)
    if path.exists():
        atomic_bytes(path, json_bytes(dict(index, state_sha256=digest)))
    return True


def _request(repo, env):
    head, before, names = _pushed_paths(repo.root, env)
    requests = [n for n in names if n.startswith(".github/requests/unclassified/")]
    if not requests:
        return None
    name = requests[0]
    rid = Path(name).stem
    if (not c.UUID.fullmatch(rid) or name != ".github/requests/unclassified/" + rid + ".json"
            or git(repo.root, "show", "-s", "--format=%P", head).decode().strip() != before
            or git(repo.root, "diff", "--no-renames", "--name-status", "-z", before, head)
            != b"A\0" + name.encode() + b"\0"
            or not git(repo.root, "ls-tree", head, "--", name).startswith(b"100644 blob ")):
        raise ValueError("Expected one new Unclassified request")
    raw = local_reader(repo.root)(name)
    if not raw or len(raw) > 1048576 or raw != git(repo.root, "show", head + ":" + name):
        raise ValueError("The request changed after submission")
    payload = json.loads(raw)
    if not isinstance(payload, dict) or payload.get("request_id") != rid:
        raise ValueError("Invalid request ID")
    if not re.fullmatch("[0-9a-f]{40}", str(payload.get("revision"))):
        raise ValueError("Invalid submission revision")
    git(repo.root, "merge-base", "--is-ancestor", payload["revision"], before)
    return payload


def stale_projections(root, targets, catalog):
    """Only restart candidate trees where the published projection is behind dev."""
    stale = set()
    for genus in targets:
        folder = root / "candidates" / genus
        path = folder / "tree_snapshot.json"
        if not path.is_file() or not json.loads(path.read_bytes()).get("curation_overlay"):
            continue
        state = (folder / "state.json").read_bytes()
        shown = catalog.get("genera", {}).get(genus, {})
        if shown.get("state_sha256") != sha(state) or shown.get("tree_status") != "current":
            stale.add(genus)
    return stale


def process(root, env):
    repo = repository(root)
    if (env.get("GITHUB_REF") != "refs/heads/dev" or env.get("GITHUB_REPOSITORY") != "Laubscher/Anelloviruses"
            or env.get("GITHUB_EVENT_NAME") not in {"push", "workflow_dispatch"}):
        raise ValueError("This job only accepts dev events")
    payload = _request(repo, env) if env["GITHUB_EVENT_NAME"] == "push" else None
    failed = False
    actor = env["GITHUB_ACTOR"]
    date = datetime.now(timezone.utc).replace(microsecond=0).isoformat()
    with candidate_lease(repo) as acquired:
        if not acquired:
            raise RuntimeError("A candidate update is running")
        recover_candidates(repo)
        if payload is None:
            from .unclassified_species import refresh as reassess
            for key, status in sorted(reassess(repo.root, {UNCLASSIFIED}, threads=4).items()):
                print(f"{key} - species review - {status}", flush=True)
            rows, _ = c.inventory(local_reader(repo.root), repo.revision())
            targets = {c.destination(r) for r in rows} & set(GENERA.values())
            for genus in GENERA.values():
                path = repo.root / "candidates" / genus / "tree_snapshot.json"
                if path.is_file() and json.loads(path.read_bytes()).get("curation_overlay"):
                    targets.add(genus)
        else:
            try:
                targets = c.apply_request(repo.root, payload, actor, date)
            except ValueError as exc:
                audit = c.state(local_reader(repo.root))
                rid = payload["request_id"]
                if rid in audit["receipts"]:
                    raise
                audit["receipts"][rid] = dict(status="failed", sha256=sha(json_bytes(payload)),
                                                actor=actor, date=date, error=str(exc)[:250])
                c._write(repo.root, {c.STATE: json_bytes(audit)})
                failed, targets = True, []
        changed = [g for g in sorted(targets) if refresh(repo, g)]
    if payload is None:
        from .review_privacy import migrate
        print("Removed separate raw downloads", migrate(repo, apply=True), flush=True)
        ref = "refs/remotes/origin/gh-pages"
        if git(repo.root, "for-each-ref", "--format=%(refname)", ref).strip() and git(
                repo.root, "ls-tree", ref, "--", "candidates/catalog.json"):
            catalog = json.loads(git(repo.root, "show", ref + ":candidates/catalog.json"))
            changed = set(changed) | stale_projections(repo.root, targets, catalog)
    if int(env.get("GITHUB_RUN_ATTEMPT", 1)) > 1 and payload is not None:
        changed = targets
    return [alias for alias, g in GENERA.items() if g in changed], failed


def main():
    aliases, failed = process(Path.cwd(), os.environ)
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        print("genera=" + " ".join(aliases), file=output)
        # The same code push already triggers the site workflow. A record request
        # still needs its own refresh, including a failure receipt.
        site = True
        if os.environ["GITHUB_EVENT_NAME"] == "push":
            head, before, names = _pushed_paths(Path.cwd(), os.environ)
            if not names and git(Path.cwd(), "diff", "--name-only", before, head, "--",
                                 "scanellome_db/candidate_pages.py", "scanellome_db/unclassified_client.js"):
                # A simultaneous site build might have read the pre-refresh ledger.
                site = bool(git(Path.cwd(), "diff", "--name-only", "HEAD", "--",
                                "candidates/Unclassified/review.json"))
        print("refresh_site=" + str(site).lower(), file=output)
        print("failed=" + str(failed).lower(), file=output)


if __name__ == "__main__":
    main()
