"""Publish persistent candidate snapshots separately from release pages."""

from copy import deepcopy
import base64
import csv
import gzip
import hashlib
from html import escape
import json
import io
from pathlib import Path
import re

from .config import GENERA, GROUPS
from .metadata import ALPHA_GROUPS
from .publication import Publisher, read_fasta
from .visualization.comparisons import comparisons
from .visualization.render_pages import render_preview


SCHEMA = "scanellome-candidate-pages-v1"
STATE_SCHEMA = "scanellome-candidate-state-v1"
HASH = re.compile(r"[a-f0-9]{64}")
COMMIT = re.compile(r"[a-f0-9]{40}")
STATE_FILES = {
    "representatives.fasta": "representatives_sha256",
    "review.json": "review_sha256",
    "review.tsv": "review_tsv_sha256",
    "members.json": "members_sha256",
}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def encoded(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def candidate_navigation(page, href="candidates/index.html"):
    """Install one Candidates link without altering release links or tree data."""
    link = '<a id="candidatesNav" href="' + escape(href, quote=True) + '">Candidates</a>'
    pattern = r'<a\b[^>]*\bid="candidatesNav"[^>]*>[^<]*</a>'
    if re.search(pattern, page):
        page, count = re.subn(pattern, lambda _: link, page)
    else:
        page, count = re.subn(
            r'(<nav\b[^>]*\baria-label="Phylogenies"[^>]*>.*?)(</nav>)',
            lambda m: m[1] + link + m[2], page, flags=re.S,
        )
    if count != 1:
        raise ValueError("Expected one phylogeny navigation bar")
    return page


def validate_state(genus, bundle):
    state, files = bundle["state"], bundle["files"]
    if genus not in GENERA.values() or state.get("schema") != STATE_SCHEMA or state.get("genus") != genus:
        raise ValueError("Invalid candidate state genus or schema")
    if type(state.get("generation")) is not int or state["generation"] < 1:
        raise ValueError("Expected a positive candidate generation")
    if not COMMIT.fullmatch(state.get("base_commit", "")):
        raise ValueError("Missing candidate base commit")
    for key in ("representatives", "open_review"):
        value = state.get("counts", {}).get(key)
        if type(value) is not int or value < 0:
            raise ValueError("Invalid candidate count: " + key)
    if not re.fullmatch(r"20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?", state.get("target_version", "")):
        raise ValueError("Invalid candidate target version")
    for name, content in files.items():
        if name not in {"state.json", *STATE_FILES} and not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Unexpected candidate file: " + name)
        if not isinstance(content, bytes):
            raise ValueError("Candidate file contents must be bytes")
    raw = files["state.json"]
    if json.loads(raw) != state or sha256(raw) != bundle["state_sha256"]:
        raise ValueError("Candidate state checksum mismatch")
    for name, key in STATE_FILES.items():
        if not HASH.fullmatch(state.get(key, "")) or sha256(files[name]) != state[key]:
            raise ValueError("Candidate file checksum mismatch: " + name)
    review = json.loads(files["review.json"])
    if not isinstance(review.get("records"), dict):
        raise ValueError("Expected canonical candidate review records")
    referenced = set()
    for entry in review["records"].values():
        name = entry.get("sequence_file", "")
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Invalid review sequence path")
        if sha256(files.get(name, b"")) != entry.get("file_sha256"):
            raise ValueError("Review sequence checksum mismatch")
        referenced.add(name)
    for row in csv.DictReader(io.StringIO(files["review.tsv"].decode()), delimiter="\t"):
        if row.get("sequence_file", "") not in referenced:
            raise ValueError("Review table references an unknown sequence")
    if state["generation"] > 1 and not HASH.fullmatch(state.get("parent_state_sha256", "")):
        raise ValueError("Missing candidate parent state checksum")
    fasta = files["representatives.fasta"]
    records = read_fasta(fasta, genus) if fasta.strip() else {}
    if state.get("counts", {}).get("representatives") != len(records):
        raise ValueError("Candidate representative count mismatch")
    return records


def record_hashes(records):
    return {key: sha256(encoded(value)) for key, value in records.items()}


def validate_tree(record, genus, state, records):
    if record.get("name") != genus or record.get("preview", {}).get("input_kind") != "candidate_representatives":
        raise ValueError("Expected a candidate representative tree")
    provenance = record.get("provenance", {})
    if provenance.get("files", {}).get(provenance.get("fasta")) != state["representatives_sha256"]:
        raise ValueError("Candidate tree input checksum differs from the state")
    if record.get("n") != len(records) or record.get("r") != len(records):
        raise ValueError("Candidate tree counts differ from the state")
    tips, pending = {}, [record["json"]["tree"]]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            if node["name"] in tips:
                raise ValueError("Duplicate candidate tree tip")
            tips[node["name"]] = node
    if set(tips) != set(records):
        raise ValueError("Candidate tree tips differ from the accepted FASTA")
    from .visualization.protein import translate_preview

    alignments = {}
    for label in ("aa", "codons"):
        rows = {}
        text = gzip.decompress(base64.b64decode(record["fasta"][label], validate=True)).decode("ascii")
        for block in text.strip().split(">")[1:]:
            header, *lines = block.splitlines()
            name = header.split()[0]
            if name in rows:
                raise ValueError("Duplicate candidate alignment entry")
            rows[name] = "".join(lines).replace("-", "").replace(".", "")
        alignments[label] = rows
    for name, (sequence, tags) in records.items():
        peptide, coding, _ = translate_preview(sequence, name)
        if alignments["codons"].get(name) != coding or alignments["aa"].get(name) != peptide:
            raise ValueError("Candidate aligned nucleotides differ from the accepted FASTA")
        if tips[name]["node_attrs"]["species"]["value"] != tags["SPECIES"]:
            raise ValueError("Candidate tree species differs from the accepted FASTA")
        if record.get("proposed_metadata", {}).get(name) != tags:
            raise ValueError("Candidate tree annotations differ from the accepted FASTA")
        if genus in GROUPS:
            group = {value: key for key, value in ALPHA_GROUPS.items()}.get(tags["GROUP"]) if genus == GENERA["alpha"] else ("NA" if tags["GROUP"] == "n/a" else tags["GROUP"])
            if tips[name]["node_attrs"].get("group", {}).get("value") != group:
                raise ValueError("Candidate tree group differs from the accepted FASTA")
    comparisons(record)


def _page(title, body, *, nested=False):
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\'; base-uri \'none\'; form-action \'none\'">'
        '<title>' + escape(title) + '</title><style>body{font:16px system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;line-height:1.5}'
        'nav{display:flex;gap:1rem}table{border-collapse:collapse;width:100%}th,td{padding:.7rem;text-align:left;border-bottom:1px solid #ccd5da}'
        'a{color:#075ca4}.notice{background:#fff3d4;padding:1rem}td{vertical-align:top}</style>'
        '<nav aria-label="Database"><a href="' + ('../../' if nested else '../') + 'index.html">Published databases</a><a href="' + ('../' if nested else '') + 'index.html">Candidates</a></nav>'
        '<h1>' + escape(title) + '</h1>' + body + '</html>'
    )


def downloads(genus):
    prefix = genus.lower() + "/"
    return ('<a download href="' + prefix + 'representatives.fasta">Candidate FASTA</a> - '
            '<a href="' + prefix + 'review.html">Review</a> - '
            '<a download href="' + prefix + 'review.tsv">Review TSV</a> - '
            '<a href="' + prefix + 'state.json">State</a>')


def render_review(genus, bundle):
    review = json.loads(bundle["files"]["review.json"])
    rows = []
    for key, entry in sorted(review["records"].items()):
        rows.append('<tr><td>' + escape(entry["accession"]) + '</td><td>' + escape(entry["status"]) +
                    '</td><td>' + escape("; ".join(entry["reasons"])) + '</td><td><a download href="' +
                    escape(entry["sequence_file"], quote=True) + '">Sequence FASTA</a></td></tr>')
    return _page(genus + " review", '<p class="notice">Candidate generation ' + str(bundle["state"]["generation"]) +
                 '. Review observations do not automatically remove historical representatives.</p><p><a download href="review.tsv">Download TSV</a> - '
                 '<a download href="review.json">Download JSON</a></p><table><thead><tr><th>Accession</th><th>Status</th><th>Reasons</th><th>Sequence</th></tr></thead><tbody>' +
                 "".join(rows) + '</tbody></table>', nested=True)


def render_catalog(entries):
    rows = []
    for genus, entry in sorted(entries.items()):
        tree = "Current tree" if entry["tree_status"] == "current" else (
            "Previous tree: generation " + str(entry["tree_generation"])
            if entry["tree_status"] == "previous" else "Tree unavailable"
        )
        rows.append('<tr><td>' + escape(genus) + '</td><td>' + str(entry["generation"]) +
                    '</td><td>' + str(entry["representatives"]) + '</td><td>' + str(entry["open_review"]) +
                    '</td><td><a href="' + genus.lower() + '.html">' + tree + '</a><br>' + downloads(genus) + '</td></tr>')
    return _page("Candidates", '<p class="notice"><strong>Provisional - review required.</strong> One current candidate and review per genus. These files are separate from published releases.</p>'
                 '<table><thead><tr><th>Genus</th><th>Generation</th><th>Representatives</th><th>Open review</th><th>Files</th></tr></thead><tbody>' +
                 "".join(rows) + '</tbody></table>')


def _existing_record(pages, genus):
    path = pages / "candidates" / (genus.lower() + ".html")
    if not path.is_file() or path.is_symlink():
        return None
    match = re.search(r'id="payload">([^<]+)</script>', path.read_text())
    if not match:
        return None
    payload = json.loads(match[1])
    return payload.get("sets", {}).get(genus.lower())


def plan(pages, states, trees, *, latest_states, producer_commit):
    """Prepare one atomic Pages update from verified, current candidate states."""
    pages = Path(pages)
    if not COMMIT.fullmatch(producer_commit):
        raise ValueError("Invalid producer commit")
    path = pages / "candidates/catalog.json"
    if path.is_symlink():
        raise ValueError("Candidate catalogue cannot be a symlink")
    catalog = json.loads(path.read_bytes()) if path.is_file() else {"schema": SCHEMA, "genera": {}}
    if catalog.get("schema") != SCHEMA:
        raise ValueError("Unsupported candidate catalogue schema")
    if not isinstance(catalog.get("genera"), dict):
        raise ValueError("Invalid candidate catalogue entries")
    for genus, entry in catalog["genera"].items():
        if genus not in GENERA.values() or not isinstance(entry, dict):
            raise ValueError("Unsupported genus in candidate catalogue")
        if any(type(entry.get(key)) is not int or entry[key] < 0 for key in ("generation", "representatives", "open_review")):
            raise ValueError("Invalid candidate catalogue counts")
        if not HASH.fullmatch(entry.get("state_sha256", "")) or not COMMIT.fullmatch(entry.get("producer_commit", "")):
            raise ValueError("Invalid candidate catalogue provenance")
        if entry.get("tree_status") not in {"current", "previous", "unavailable"} or (
            entry.get("tree_generation") is not None and type(entry["tree_generation"]) is not int
        ):
            raise ValueError("Invalid candidate catalogue tree status")
    catalog = deepcopy(catalog)
    files = {}
    for genus, bundle in sorted(states.items()):
        records = validate_state(genus, bundle)
        current = latest_states.get(genus)
        if current is None:
            raise ValueError("Missing authoritative candidate state")
        validate_state(genus, current)
        if current["state_sha256"] != bundle["state_sha256"]:
            raise ValueError("Candidate state changed after the tree run")
        state = bundle["state"]
        old = catalog["genera"].get(genus)
        if old and (state["generation"] < old["generation"] or (
            state["generation"] == old["generation"] and bundle["state_sha256"] != old["state_sha256"]
        )):
            raise ValueError("An older or conflicting candidate cannot replace the published state")
        if old and state["generation"] == old["generation"] + 1 and state["parent_state_sha256"] != old["state_sha256"]:
            raise ValueError("Candidate parent state differs from the published state")
        hashes = record_hashes(records)
        tree = trees.get(genus)
        error = "Tree construction has not completed for this candidate generation."
        if isinstance(tree, dict) and "json" in tree:
            validate_tree(tree, genus, state, records)
            tree = deepcopy(tree)
            tree["candidate_snapshot"] = {
                "state_sha256": bundle["state_sha256"], "generation": state["generation"],
                "producer_commit": producer_commit, "representatives_sha256": state["representatives_sha256"],
                "records": hashes,
            }
        else:
            if isinstance(tree, dict) and tree.get("error"):
                error = str(tree["error"])
            tree = _existing_record(pages, genus)
            snapshot = tree.get("candidate_snapshot", {}) if tree else {}
            prior = snapshot.get("records", {})
            if not prior or any(hashes.get(key) != value for key, value in prior.items()):
                tree = None
            else:
                validate_tree(tree, genus, {"representatives_sha256": snapshot["representatives_sha256"]}, {key: records[key] for key in prior})
        status = "unavailable"
        generation = None
        if tree:
            generation = tree["candidate_snapshot"]["generation"]
            status = "current" if tree["candidate_snapshot"]["representatives_sha256"] == state["representatives_sha256"] else "previous"
            tree["candidate_publication"] = {
                "generation": state["generation"], "tree_generation": generation,
                "state_sha256": bundle["state_sha256"], "status": status,
                "representatives": len(records), "open_review": state["counts"].get("open_review", 0),
            }
            page = render_preview(tree, public=True)
        else:
            page = _page(genus + " candidate", '<p class="notice"><strong>Provisional candidate - generation ' + str(state["generation"]) +
                         '.</strong> No compatible tree is available. The current FASTA and review remain accessible.</p><p>' + downloads(genus) + '</p><p>' + escape(error) + '</p>')
        key = genus.lower()
        files["candidates/" + key + ".html"] = page.encode()
        for name in ("state.json", "representatives.fasta", "review.json", "review.tsv"):
            files["candidates/" + key + "/" + name] = bundle["files"][name]
        for entry in json.loads(bundle["files"]["review.json"])["records"].values():
            name = entry["sequence_file"]
            files["candidates/" + key + "/" + name] = bundle["files"][name]
        files["candidates/" + key + "/review.html"] = render_review(genus, bundle).encode()
        catalog["genera"][genus] = {
            "generation": state["generation"], "target_version": state["target_version"],
            "state_sha256": bundle["state_sha256"], "producer_commit": producer_commit,
            "representatives_sha256": state["representatives_sha256"],
            "representatives": len(records), "open_review": state["counts"].get("open_review", 0),
            "tree_status": status, "tree_generation": generation,
        }
    files["candidates/catalog.json"] = encoded(catalog)
    files["candidates/index.html"] = render_catalog(catalog["genera"]).encode()
    files["candidates/viewer-source.zip"] = (Path(__file__).parent / "visualization/viewer-source.zip").read_bytes()
    original = (pages / "index.html").read_text()
    files["index.html"] = candidate_navigation(original).encode()
    return files


def _state_at(service, ref, genus):
    prefix = "candidates/" + genus + "/"
    raw = service.blob(ref, prefix + "state.json")
    if raw is None:
        return None
    state = json.loads(raw)
    files = {"state.json": raw}
    for name in STATE_FILES:
        content = service.blob(ref, prefix + name)
        if content is None:
            raise ValueError("Missing committed candidate file: " + prefix + name)
        files[name] = content
    for entry in json.loads(files["review.json"]).get("records", {}).values():
        name = entry.get("sequence_file", "")
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Invalid committed review sequence path")
        content = service.blob(ref, prefix + name)
        if content is None:
            raise ValueError("Missing committed review sequence")
        files[name] = content
    result = {"state": state, "files": files, "state_sha256": sha256(raw)}
    validate_state(genus, result)
    return result


def publish_candidates(repo, bundle, producer_commit, api=None, *, genera=None, dry_run=True):
    """Project committed candidate states to Pages without creating releases."""
    service = Publisher(repo)
    if not COMMIT.fullmatch(producer_commit):
        raise ValueError("Invalid producer commit")
    bundle = Path(bundle)
    trees = {}
    for path in sorted(bundle.rglob("tree.json")):
        if path.is_symlink():
            raise ValueError("Candidate tree cannot be a symlink")
        record = json.loads(path.read_bytes())
        name = record.get("name")
        if name not in GENERA.values() or name in trees:
            raise ValueError("Unexpected or duplicate candidate tree")
        trees[name] = record
    if genera is None:
        summary = bundle / "summary.json"
        genera = [row["genus"] for row in json.loads(summary.read_bytes())["exports"]] if summary.is_file() else list(trees)
    genera = list(dict.fromkeys(genera))
    if not genera or any(genus not in GENERA.values() for genus in genera):
        raise ValueError("Select configured candidate genera")
    states = {genus: _state_at(service, producer_commit, genus) for genus in genera}
    if any(value is None for value in states.values()):
        raise ValueError("Producer commit does not contain the candidate state")
    for state in states.values():
        service.git("merge-base", "--is-ancestor", state["state"]["base_commit"], producer_commit)

    def authoritative():
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
        service.git("merge-base", "--is-ancestor", producer_commit, "origin/dev")
        latest = {genus: _state_at(service, "origin/dev", genus) for genus in genera}
        if any(latest[genus] is None or latest[genus]["state_sha256"] != states[genus]["state_sha256"] for genus in genera):
            raise ValueError("Candidate state changed before publication")
        return latest

    latest = authoritative()

    def planner(pages):
        current = pages / "candidates/catalog.json"
        if current.is_file():
            for genus, prior in json.loads(current.read_bytes()).get("genera", {}).items():
                if genus in states:
                    service.git("merge-base", "--is-ancestor", prior["producer_commit"], producer_commit)
        return plan(pages, states, trees, latest_states=authoritative(), producer_commit=producer_commit)

    if dry_run:
        return {"genera": genera, "states": {genus: item["state_sha256"] for genus, item in latest.items()}, "producer_commit": producer_commit}
    if api is None:
        raise ValueError("A GitHub client is required to publish candidate pages")
    return service.commit_pages(api, planner, "Update candidate trees - " + ", ".join(genera), before_push=lambda _pages: authoritative())
