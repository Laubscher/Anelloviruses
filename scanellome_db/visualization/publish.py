import base64
import gzip
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import signal
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from ..specimen_view import display_index, reference_link
from .render_pages import SMALL, Releases, cards, render
from .release_hosts import enrich_public
from .tree_assets import cached_comparison, cached_protein_comparison, restore_alignments
from .sample_info import sample_history
from ..config import GROUPS, PRERELEASE_GENERA, genus_directories

HERE = Path(__file__).resolve().parent
INITIAL_HASH = "5b26f997bd5f026a04e4a659e7b3e0692d68760f61c2e9fdfc43022bb58e4a54"
MARKER = "<!-- SCANellome genus trees v1 -->"
TREE_GENERA = PRERELEASE_GENERA
KEYS = tuple(genus.lower() for genus in TREE_GENERA)
INITIAL_KEYS = tuple(genus.lower() for genus in SMALL)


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
    if "preview" in record:
        raise ValueError("Candidate tree previews cannot be published as release trees")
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
    stars = {
        key for key, attrs in leaves.items()
        if attrs["representative"]["value"] == "Representative"
    }
    reps = len(stars)
    review = record.get("review")
    if review is not None:
        omitted = set(review["omitted_representatives"])
        excluded = {row["accession"] for row in review["exclusions"]}
        if (
            review["database_files"] != len(leaves) + review["omitted_files"]
            or review["omitted_files"] < 0
            or not review["released_representatives"]
            or review["released_representatives"] != reps + len(omitted)
            or not omitted <= excluded
            or excluded.intersection(leaves)
        ):
            raise ValueError(f"Tree omissions are inconsistent for {genus}")
    species = Counter(a["species"]["value"] for a in leaves.values())
    if (
        not leaves
        or len(leaves) != record["n"]
        or reps != record["r"]
        or (not reps and review is None)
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
    if "single_iq" in record:
        from .single_page import validate_single
        validate_single(record, leaves)
    if "iqtree" in record or "aa_newick" in record:
        from .dual_trees import validate_pair
        validate_pair(record.get("iqtree"), record["newick"], record.get("aa_newick"), leaves,
                      fasta=record["fasta"], public=True)
    return leaves, stars


def validate_release(record, item, revision, report):
    from .collect import tip_digest

    leaves, stars = validate(record, item["genus"])
    review = report["review"]
    omitted = set(review["omitted_representatives"])
    if (
        record["revision"] != revision
        or record["version"] != item["version"]
        or record["repVersion"] != item.get("rep_version", item["version"])
        or record.get("review") != review
        or tip_digest(leaves) != report["tips_sha256"]
        or (stars | omitted) != set(item["records"])
    ):
        raise ValueError("Release does not match the tree")


def initial():
    seed = (HERE / "initial.json").read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(seed).hexdigest() != INITIAL_HASH:
        raise ValueError("The reviewed initial data changed")
    data = json.loads(seed)
    if set(data) != set(INITIAL_KEYS):
        raise ValueError("Expected six reviewed trees")
    for genus in SMALL:
        validate(data[genus.lower()], genus)
    return data


def build(item, revision, repo):
    from .collect import inspect_genus, TreeInputError

    genus = item["genus"]
    if (
        subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=repo, text=True
        ).strip()
        != revision
    ):
        raise ValueError("The release requires a checkout of the triggering commit")
    if (repo / item["path"]).read_bytes() != item["data"]:
        raise ValueError("Representative file differs from the published FASTA")
    folders = [str(path.relative_to(repo)) for path in genus_directories(repo / "src", genus)]
    if subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=all", "--", *folders],
        cwd=repo,
    ):
        raise ValueError("Uncommitted changes in tree input directories for " + genus)
    rep_version = item.get("rep_version", item["version"])
    report = inspect_genus(repo, genus, rep_version)
    if rep_version != item["version"]:
        report["tree_version"] = item["version"]
        report["representative_tag"] = item["tag"]
    report["revision"] = revision
    report["tree_status"] = "ready" if report["ready"] else "blocked"
    report_root = os.environ.get("SCANELLOME_TREE_REPORTS")
    report_path = None
    if report_root:
        report_path = Path(report_root) / (item["tag"] + ".inputs.json")
        report_path.parent.mkdir(parents=True, exist_ok=True)

    def save_report():
        if report_path:
            report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    save_report()
    if not report["ready"]:
        raise TreeInputError(report)
    review = report["review"]
    if review["exclusions"]:
        print(
            f"{genus} {item['version']} - {review['omitted_files']} individual files and "
            f"{len(review['omitted_representatives'])} released representatives omitted from the tree. "
            "See the tree input report."
        )
    env = {k: v for k, v in os.environ.items() if k not in ("GH_TOKEN", "GITHUB_TOKEN")}
    try:
        with tempfile.TemporaryDirectory(prefix="scanellome-tree-") as temporary:
            output = Path(temporary) / "view.json"
            command = [
                sys.executable, "-B", "-m", "scanellome_db.visualization.trees",
                genus, item["version"], revision, str(output),
            ]
            if item.get("prepared_single") is not None:
                output.write_text(json.dumps(item["prepared_single"], allow_nan=False))
            elif item.get("prepared_pair") is not None:
                from .trees import build as assemble
                assemble(repo, genus, item["version"], revision, output,
                         prepared_pair=item["prepared_pair"], rep_version=rep_version)
            else:
                # Limit each large genus separately; two builds can run concurrently.
                timeout = 9000 if genus in GROUPS else 900
                with subprocess.Popen(command, env=env, cwd=repo, start_new_session=True) as process:
                    try:
                        code = process.wait(timeout=timeout)
                    except subprocess.TimeoutExpired:
                        try:
                            os.killpg(process.pid, signal.SIGTERM)
                        except ProcessLookupError:
                            pass
                        try:
                            process.wait(timeout=10)
                        except subprocess.TimeoutExpired:
                            pass
                        finally:
                            # The parent can exit before an aligner descendant.
                            try:
                                os.killpg(process.pid, signal.SIGKILL)
                            except ProcessLookupError:
                                pass
                            process.wait()
                        raise RuntimeError(f"Tree construction exceeded {timeout} seconds for {genus}") from None
                    if code:
                        raise RuntimeError(f"Tree construction failed for {genus} (exit {code})")
            record = json.loads(output.read_text())
        validate_release(record, item, revision, report)
        report["tree_status"] = "complete"
        save_report()
        return record
    except Exception as exc:
        report["tree_status"] = "failed"
        report["error"] = str(exc)
        save_report()
        raise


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


def plan(pages, index, items, revision, bootstrap, repo, *, web=False, metadata_repo=None, sample_repo=None):
    requested = {}
    for item in items:
        name = item["genus"]
        if name in TREE_GENERA and (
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
    tables, tables_aa = {}, {}
    for genus in TREE_GENERA:
        key = genus.lower()
        existing = folder / (key + ".html")
        if not existing.exists():
            if first or genus not in SMALL:
                continue
            raise ValueError("Missing published tree - " + genus)
        document = existing.read_text()
        data = payload(document)
        if set(data) != {key}:
            raise ValueError("Unexpected existing tree in " + existing.name)
        restore_alignments(existing, data[key])
        validate(data[key], genus)
        if key not in current or not first or version(data[key]["version"]) > version(
            current[key]["version"]
        ):
            current[key] = data[key]
            if bootstrap or first:
                tables[key] = cached_comparison(existing, document, key, web=web)
                if "iqtree" in data[key]:
                    tables_aa[key] = cached_protein_comparison(existing, document, data[key]["aa_newick"], web=web)
    files, errors = {}, []
    refresh = first or bootstrap
    catalog_refresh = refresh
    changed = set(current) if refresh else set()
    queued = []
    for name, item in requested.items():
        key = name.lower()
        try:
            old = current.get(key)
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
            already = version(old["version"]) if old else None
            if (old and item.get("rep_version", item["version"]) != item["version"]
                    and (new != already or old["repVersion"] != item["rep_version"]
                         or old["revision"] != revision)):
                raise ValueError("The reviewed tree snapshot changed. Retaining the current tree.")
            if old and (new < already or (
                new == already and old["repVersion"] == item["version"]
                and not item.get("prepared_pair") and not item.get("prepared_single")
            )):
                print(f"Tree already current for {name}")
                continue
            queued.append((key, item))
        except Exception as exc:
            errors.append(f"{name} {item['version']} - tree not updated. {exc}")

    metadata_repo = repo if metadata_repo is None else metadata_repo
    history = sample_history(metadata_repo, sample_repo) if refresh or queued else {}
    prepared = {}
    specimens = display_index(metadata_repo) if refresh or queued else {}
    with ThreadPoolExecutor(max_workers=2) as executor:
        jobs = [(key, item, executor.submit(build, item, revision, repo)) for key, item in queued]
        for key, item, future in jobs:
            name = item["genus"]
            try:
                candidate = future.result()
                validate(candidate, name)
                enrich_public(metadata_repo, candidate, history, item, specimens=specimens)
                pending = {}
                html = render(pages, "tree", {key: candidate}, key, assets=pending if web else None)
                if restore_alignments(folder / (key + ".html"), payload(html)[key], pending) != candidate:
                    raise ValueError("Tree export failed for " + key)
                if key not in current:
                    catalog_refresh = True
                elif not catalog_refresh:
                    index = show_card(index, key, candidate)
                current[key] = candidate
                files.update(pending)
                prepared[key] = html
                changed.add(key)
                print(
                    f"{name} {item['version']} - {candidate['n']} accessions, {candidate['r']} representatives"
                )
            except Exception as exc:
                errors.append(f"{name} {item['version']} - tree not updated; previous page retained when available. {exc}")
    if catalog_refresh:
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
        if key not in prepared:
            enrich_public(metadata_repo, current[key], history, specimens=specimens)
        html = prepared.get(key) or render(pages, "tree", current, key, cached_comparison=tables.get(key),
                                            assets=files if web else None,
                                            **({"cached_aa": tables_aa[key]} if key in tables_aa else {}))
        if "single_iq" in current[key]:
            from .single_page import single_view
            html = single_view(html, current[key])
        if restore_alignments(folder / (key + ".html"), payload(html)[key], files) != current[key]:
            raise ValueError("Tree export failed for " + key)
        files[f"phylogeny/{key}.html"] = html.encode("utf-8")
    if specimens or (folder / "references.html").is_file():
        from ..specimen_report import report_files
        reports = report_files(current.values(), "phylogeny")
        files.update(reports)
        index = reference_link(index, bool(reports), public=True)
    if release_tags(index) != tags or any(
        index.count(f'href="phylogeny/{k}.html"') != 1 for k in current
    ):
        raise ValueError("Catalog validation failed")
    return index, files, errors
