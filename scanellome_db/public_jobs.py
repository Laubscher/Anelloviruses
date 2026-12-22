"""Plan and publish IQ-TREE pairs for a tagged release using its original source data."""

import argparse
from contextlib import contextmanager
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile

from .config import GENERA, PRERELEASE_GENERA, save_json
from .core import atomic_bytes
from .publication import GitHub, NAME, Publisher, historical_version, read_fasta
from .visualization.collect import read_genus
from .visualization.publish import initial, plan, release_tags


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _legacy_release(service, genus, path, label, data):
    """Only a reviewed tree with a separately versioned representative set may use an alias."""
    reviewed = initial().get(genus.lower())
    if (not reviewed or reviewed["repVersion"] != label
            or historical_version(reviewed["version"]) <= historical_version(label)
            or service.blob(reviewed["revision"], path) != data):
        raise ValueError("No matching published FASTA tag for " + Path(path).stem)

    # Some early releases used the genus alone as their tag. Do not accept
    # a historical file merely carried along in a newer release directory.
    matches = []
    tags = service.git("tag", "--list", genus, genus + "_20*").decode().splitlines()
    for tag in tags:
        if tag != genus and not re.fullmatch(re.escape(genus) + r"_20[0-9]{2}\.[0-9]+", tag):
            continue
        commit = service.tag_commit(tag)
        paths = service.git("ls-tree", "-r", "--name-only", commit, "--", "FASTA/").decode().splitlines()
        versions = [m for p in paths if (m := NAME.fullmatch(p)) and m[1] == genus]
        if not versions:
            continue
        latest = max(versions, key=lambda m: historical_version(m[2]))
        if (tag in (genus, Path(latest[0]).stem)
                and historical_version(latest[2]) < historical_version(label)
                and service.blob(commit, latest[0]) == data):
            matches.append(tag)
    if len(matches) != 1:
        raise ValueError(f"Expected one identical historical FASTA for {path}, found {len(matches)}")
    print(f"{genus}: tree {reviewed['version']}, representatives {label}, verified tag {matches[0]}")
    return matches[0], reviewed["version"], reviewed["revision"]


def release(service, alias):
    genus = GENERA.get(alias)
    if genus not in PRERELEASE_GENERA:
        raise ValueError("Unsupported public genus")
    head = service.git("rev-parse", "HEAD").decode().strip()
    if head != os.environ.get("GITHUB_SHA", head):
        raise ValueError("Wrong workflow revision")
    paths = service.git("ls-tree", "-r", "--name-only", head, "--", "FASTA/").decode().splitlines()
    matches = [m for path in paths if (m := NAME.fullmatch(path)) and m[1] == genus]
    if not matches:
        raise ValueError("No public FASTA for " + genus)
    selected = max(matches, key=lambda m: historical_version(m[2]))
    path, label = selected[0], selected[2]
    tag = Path(path).stem
    commit = service.tag_commit(tag)
    data = service.blob(head, path)
    if not data or (commit and service.blob(commit, path) != data):
        raise ValueError("No matching published FASTA tag for " + tag)
    if commit is None:
        tag, tree_version, revision = _legacy_release(service, genus, path, label, data)
    else:
        tree_version = label
        # The release branch contains FASTAs only. Older releases record their source on dev.
        message = service.git("log", "-1", "--format=%B", commit).decode()
        source = re.search(r"^Source-(?:main|dev): ([0-9a-f]{40})$", message, re.M)
        revision = source[1] if source else service.git(
            "log", "-1", "--format=%H", "--diff-filter=A", "--no-renames", head, "--", path
        ).decode().strip()
    if not re.fullmatch("[0-9a-f]{40}", revision) or service.blob(revision, path) != data:
        raise ValueError("Cannot verify source revision for " + tag)
    service.git("merge-base", "--is-ancestor", revision, head)
    return dict(genus=genus, version=tree_version, rep_version=label,
                path=path, data=data, tag=tag, revision=revision,
                records=read_fasta(data, genus, strict=False))


@contextmanager
def snapshot(service, item):
    """Use historical input files only. Tooling always comes from the workflow commit."""
    with tempfile.TemporaryDirectory(prefix="public-source-") as root:
        path = Path(root) / "snapshot"
        service.git("worktree", "add", "--detach", str(path), item["revision"])
        try:
            if (path / item["path"]).read_bytes() != item["data"]:
                raise ValueError("Wrong representative FASTA in public snapshot")
            yield path
        finally:
            service.git("worktree", "remove", "--force", str(path))


def unit_for(item, data):
    return dict(unit="public-" + item["tag"].lower(), translation="public", digest=_sha(data),
                tag=item["tag"], source_sha=item["revision"], representatives_sha256=_sha(item["data"]))


def prepare(folder, item, source):
    data, metadata, _ = read_genus(source, item["genus"], item["rep_version"])
    if len(metadata) < 4:
        raise ValueError("At least four eligible tips are needed for public IQ-TREE support")
    unit = unit_for(item, data)
    path = folder / unit["unit"]
    path.mkdir(parents=True)
    atomic_bytes(path / "input.fa", data)
    save_json(path / "unit.json", unit)
    if "GITHUB_OUTPUT" in os.environ:
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as out:
            for key in ("unit", "digest"):
                print(f"{key}={unit[key]}", file=out)
    return unit


def publish(folder, item, source, service, api):
    data, _, _ = read_genus(source, item["genus"], item["rep_version"])
    expected = unit_for(item, data)
    pair = folder / expected["unit"]
    if (pair.resolve() != pair.absolute() or (pair / "unit.json").is_symlink()
            or json.loads((pair / "unit.json").read_bytes()) != expected):
        raise ValueError("Incorrect public release or alignment input")
    prepared = dict(item, prepared_pair=pair.absolute())

    def planner(checkout):
        index = (checkout / "index.html").read_text(encoding="utf-8")
        current = release_tags(index).get(item["genus"])
        if not current or current[0] != item["tag"]:
            raise ValueError("The published release changed. Retaining the current tree.")
        # The original six-tree snapshot predates the public sample and exemplar tables.
        metadata_repo = service.repo if item["rep_version"] != item["version"] else source
        updated, files, errors = plan(checkout, index, [prepared], item["revision"], False, source,
                                      web=True, metadata_repo=metadata_repo, sample_repo=service.repo)
        if errors:
            raise ValueError(" | ".join(errors))
        if "phylogeny/" + item["genus"].lower() + ".html" not in files:
            raise ValueError("No verified public IQ-TREE page was produced")
        return {**files, "index.html": updated.encode("utf-8")}

    return service.commit_pages(api, planner, "Publish IQ-TREE NT and AA - " + item["tag"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["prepare", "publish", "refresh"])
    cli.add_argument("--genus")
    cli.add_argument("--folder", type=Path)
    args = cli.parse_args()
    service = Publisher(Path.cwd())
    if args.action == "refresh":
        if args.genus or args.folder:
            cli.error("Refresh uses existing public trees only")
        service.require_main()
        revision = service.git("rev-parse", "HEAD").decode().strip()
        if revision != os.environ.get("GITHUB_SHA", revision):
            raise ValueError("Wrong workflow revision")
        api = GitHub("Laubscher/Anelloviruses", os.environ["GH_TOKEN"])
        service.update_pages([], api, revision, bootstrap=True, defer_trees=True)
        return
    if not args.genus or not args.folder:
        cli.error("Both --genus and --folder are required")
    if args.action == "publish":
        service.require_main()
    item = release(service, args.genus)
    with snapshot(service, item) as source:
        if args.action == "prepare":
            prepare(args.folder, item, source)
        else:
            api = GitHub("Laubscher/Anelloviruses", os.environ["GH_TOKEN"])
            publish(args.folder, item, source, service, api)


if __name__ == "__main__":
    main()
