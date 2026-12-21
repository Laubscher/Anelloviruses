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
from .visualization.publish import plan, release_tags


def _sha(data):
    return hashlib.sha256(data).hexdigest()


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
    if not commit or not data or service.blob(commit, path) != data:
        raise ValueError("No matching published FASTA tag for " + tag)
    # The release branch contains FASTAs only. Older releases record their source on dev.
    message = service.git("log", "-1", "--format=%B", commit).decode()
    source = re.search(r"^Source-(?:main|dev): ([0-9a-f]{40})$", message, re.M)
    revision = source[1] if source else service.git(
        "log", "-1", "--format=%H", "--diff-filter=A", "--no-renames", head, "--", path
    ).decode().strip()
    if not re.fullmatch("[0-9a-f]{40}", revision) or service.blob(revision, path) != data:
        raise ValueError("Cannot verify source revision for " + tag)
    service.git("merge-base", "--is-ancestor", revision, head)
    return dict(genus=genus, version=label, path=path, data=data, tag=tag, revision=revision,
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
    data, metadata, _ = read_genus(source, item["genus"], item["version"])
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
    data, _, _ = read_genus(source, item["genus"], item["version"])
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
        updated, files, errors = plan(checkout, index, [prepared], item["revision"], False, source, web=True)
        if errors:
            raise ValueError(" | ".join(errors))
        if "phylogeny/" + item["genus"].lower() + ".html" not in files:
            raise ValueError("No verified public IQ-TREE page was produced")
        return {**files, "index.html": updated.encode("utf-8")}

    return service.commit_pages(api, planner, "Publish IQ-TREE NT and AA - " + item["tag"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["prepare", "publish"])
    cli.add_argument("--genus", required=True)
    cli.add_argument("--folder", type=Path, required=True)
    args = cli.parse_args()
    service = Publisher(Path.cwd())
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
