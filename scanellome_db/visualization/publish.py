import base64
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from .render_pages import SMALL, Releases, cards, render

HERE = Path(__file__).resolve().parent
INITIAL_HASH = "5b26f997bd5f026a04e4a659e7b3e0692d68760f61c2e9fdfc43022bb58e4a54"
MARKER = "<!-- SCANellome genus trees v1 -->"
KEYS = tuple(genus.lower() for genus in SMALL)


def version(label):
    if not re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*", label):
        raise ValueError(f"Invalid genus version {label}")
    return tuple(int(k) for k in label.split("."))


def release_tags(index):
    parser = Releases()
    parser.feed(index)
    return parser.tags


def payload(html):
    match = re.search(
        r'<script type="application/json" id="payload">([^<]+)</script>', html
    )
    if match is None:
        raise ValueError("Missing embedded data")
    return json.loads(match[1])["sets"]


def validate(record, genus):
    if record["name"] != genus or not re.fullmatch("[0-9a-f]{40}", record["revision"]):
        raise ValueError(f"Unexpected source for {genus}")
    version(record["version"])
    version(record["repVersion"])
    leaves = {}
    pending = [record["json"]["tree"]]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            if node["name"] in leaves:
                raise ValueError(f"Repeated tip in {genus}")
            leaves[node["name"]] = node["node_attrs"]
    reps = sum(
        a["representative"]["value"] == "Representative" for a in leaves.values()
    )
    species = Counter(a["species"]["value"] for a in leaves.values())
    if (
        not leaves
        or len(leaves) != record["n"]
        or reps != record["r"]
        or not reps
        or dict(species) != record["species"]
        or not record["newick"].strip().endswith(";")
    ):
        raise ValueError(f"Tree counts or exports are inconsistent for {genus}")
    widths = []
    for label in ("aa", "codons"):
        data = gzip.decompress(
            base64.b64decode(record["fasta"][label], validate=True)
        ).decode("ascii")
        rows = data.strip().split(">")[1:]
        names = [row.splitlines()[0].split()[0] for row in rows]
        lengths = {len("".join(row.splitlines()[1:])) for row in rows}
        if Counter(names) != Counter(leaves.keys()) or len(lengths) != 1:
            raise ValueError(f"Invalid {label} alignment for {genus}")
        widths.append(lengths.pop())
    if not widths[0] or widths[1] != 3 * widths[0]:
        raise ValueError(f"Inconsistent alignment lengths for {genus}")


def initial():
    seed = (HERE / "initial.json").read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(seed).hexdigest() != INITIAL_HASH:
        raise ValueError("The reviewed initial data changed")
    data = json.loads(seed)
    if set(data) != set(KEYS):
        raise ValueError("Expected six reviewed trees")
    for genus in SMALL:
        validate(data[genus.lower()], genus)
    return data


def build(item, revision, repo):
    genus = item["genus"]
    if (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=repo, text=True
        ).strip()
        != revision
    ):
        raise ValueError("The release requires a checkout of the triggering dev commit")
    if (repo / item["path"]).read_bytes() != item["data"]:
        raise ValueError("Representative file differs from the published FASTA")
    folder = f"src/db_{genus}-NA"
    if subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=all", "--", folder],
        cwd=repo,
    ):
        raise ValueError("Uncommitted changes in " + folder)
    env = {k: v for k, v in os.environ.items() if k not in ("GH_TOKEN", "GITHUB_TOKEN")}
    with tempfile.TemporaryDirectory(prefix="scanellome-tree-") as temporary:
        output = Path(temporary) / "view.json"
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-m",
                "scanellome_db.visualization.trees",
                genus,
                item["version"],
                revision,
                str(output),
            ],
            env=env,
            cwd=repo,
            timeout=900,
            check=True,
        )
        record = json.loads(output.read_text())
    validate(record, genus)
    if (
        record["revision"] != revision
        or record["version"] != item["version"]
        or record["repVersion"] != item["version"]
        or record["r"] != len(item["records"])
    ):
        raise ValueError("Release does not match the tree")
    return record


def show_card(index, key, record):
    pattern = re.compile(
        r'<a\b[^>]*\bdata-key="'
        + re.escape(key)
        + r'"[^>]*>[^<]*<small>[^<]*</small></a>'
    )
    index, count = pattern.subn(lambda match: cards({key: record}, False), index)
    if count != 1:
        raise ValueError("Missing or duplicated tree card for " + key)
    return index


def plan(pages, index, items, revision, bootstrap, repo):
    requested = {}
    for item in items:
        name = item["genus"]
        if name in SMALL and (
            name not in requested
            or version(item["version"]) > version(requested[name]["version"])
        ):
            requested[name] = item
    if not bootstrap and not requested:
        return index, {}, []
    folder = pages / "phylogeny"
    if folder.is_symlink() or any(
        (folder / f).is_symlink()
        for f in ["reader.js", "viewer-source.zip", *(key + ".html" for key in KEYS)]
    ):
        raise ValueError("Unexpected symlink in the tree directory")
    for asset in ("bgT.jpg", "blue.png", "assets/fonts/AdventPro-Medium.ttf"):
        if not (pages / asset).is_file():
            raise ValueError("Missing existing Pages asset " + asset)
    tags = release_tags(index)
    first = MARKER not in index
    if first and not bootstrap:
        raise ValueError(
            "Run the installation commit first to publish the six approved trees"
        )
    current = initial() if first else {}
    for genus in SMALL:
        key = genus.lower()
        existing = folder / (key + ".html")
        if first and not existing.exists():
            continue
        data = payload(existing.read_text())
        if set(data) != {key}:
            raise ValueError("Unexpected existing tree in " + existing.name)
        validate(data[key], genus)
        if not first or version(data[key]["version"]) > version(
            current[key]["version"]
        ):
            current[key] = data[key]
    files, errors = {}, []
    refresh = first or bootstrap
    changed = set(KEYS) if refresh else set()
    for name, item in requested.items():
        key = name.lower()
        try:
            old = current[key]
            tag = tags[name][0]
            if tag != item["tag"]:
                if "_" in tag and version(tag.split("_")[1]) > version(item["version"]):
                    print(
                        f"Skipping older release {item['tag']} (current download {tag})"
                    )
                    continue
                raise ValueError(
                    "The download link does not point to the published release"
                )
            new = version(item["version"])
            already = version(old["version"])
            if new < already or (
                new == already and old["repVersion"] == item["version"]
            ):
                print(f"Tree already current for {name}")
                continue
            candidate = build(item, revision, repo)
            if not refresh:
                index = show_card(index, key, candidate)
            current[key] = candidate
            changed.add(key)
            print(
                f"{name} {item['version']} - {candidate['n']} accessions, {candidate['r']} representatives"
            )
        except Exception as exc:
            errors.append(f"{name} {item['version']} - previous tree retained. {exc}")
    if refresh:
        index = render(pages, "catalog", current, index=index).replace(
            "<head>", "<head>\n" + MARKER, 1
        )
        files["phylogeny/reader.js"] = (HERE / "reader.js").read_bytes()
        files["phylogeny/viewer-source.zip"] = (HERE / "viewer-source.zip").read_bytes()
    elif (
        not (folder / "reader.js").is_file()
        or not (folder / "viewer-source.zip").is_file()
    ):
        raise ValueError("Missing Auspice reader")
    for key in sorted(changed):
        html = render(pages, "tree", current, key)
        if payload(html) != {key: current[key]}:
            raise ValueError("Tree export failed for " + key)
        files[f"phylogeny/{key}.html"] = html.encode("utf-8")
    if release_tags(index) != tags or any(
        index.count(f'href="phylogeny/{k}.html"') != 1 for k in KEYS
    ):
        raise ValueError("Catalog validation failed")
    return index, files, errors
