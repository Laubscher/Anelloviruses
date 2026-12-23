"""Publish persistent candidate snapshots separately from release pages."""

from copy import deepcopy
from collections import Counter
import base64
import csv
import gzip
import hashlib
from html import escape
import json
import io
import os
from pathlib import Path
import re

from .config import GENERA, GROUPS
from . import group_check, representative_alignments, start_alerts
from .metadata import ALPHA_GROUPS, version as parse_version
from .mirror_catalog import require_publishable
from .no_hit import review_sets
from .tree_ignores import committed_ignores, tree_review_sets
from .species_numbering import committed_names, proposals, reserved_names
from .candidate_state import metadata_only, review_key
from .publication import Publisher, read_fasta
from .registry import parse as parse_registry
from .visualization.comparisons import comparisons
from .visualization.render_pages import candidate_fasta_links, render_preview
from .visualization.tree_assets import restore_alignments
from .visualization.sample_info import enrich_tree, mark_exemplars
from .visualization.tip_history import mark_new_accessions, published_accessions
from .sample_metadata import validate_samples
from .specimen_view import display_index, enrich_specimens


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
TREE_FILES = {"all_sequences.fasta": "all_sequences_sha256", "tree_snapshot.json": "tree_snapshot_sha256"}
ANNOTATION_FILES = {"annotations.json": "annotations_sha256"}


def state_files(state):
    fields = dict(STATE_FILES)
    if any(key in state for key in TREE_FILES.values()):
        fields.update(TREE_FILES)
    if "annotations_sha256" in state:
        fields.update(ANNOTATION_FILES)
    if "samples_sha256" in state:
        fields["samples.json"] = "samples_sha256"
    return fields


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
    generation = state.get("generation")
    parent = state.get("parent_state_sha256")
    if type(generation) is not int or generation < 0:
        raise ValueError("Expected a non-negative candidate generation")
    if (generation > 1 or parent is not None) and (not isinstance(parent, str) or not HASH.fullmatch(parent)):
        raise ValueError("Invalid candidate parent state checksum")
    if not COMMIT.fullmatch(state.get("base_commit", "")):
        raise ValueError("Missing candidate base commit")
    for key in ("representatives", "open_review"):
        value = state.get("counts", {}).get(key)
        if type(value) is not int or value < 0:
            raise ValueError("Invalid candidate count: " + key)
    if not re.fullmatch(r"20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?", state.get("target_version", "")):
        raise ValueError("Invalid candidate target version")
    required = state_files(state)
    for name, content in files.items():
        if name not in {"state.json", *required} and not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Unexpected candidate file: " + name)
        if not isinstance(content, bytes):
            raise ValueError("Candidate file contents must be bytes")
    raw = files["state.json"]
    if json.loads(raw) != state or sha256(raw) != bundle["state_sha256"]:
        raise ValueError("Candidate state checksum mismatch")
    for name, key in required.items():
        if not HASH.fullmatch(state.get(key, "")) or name not in files or sha256(files[name]) != state[key]:
            raise ValueError("Candidate file checksum mismatch: " + name)
    if "samples.json" in required:
        validate_samples(json.loads(files["samples.json"]))
    if "annotations.json" in required:
        from .candidate_annotations import validate_annotations
        validate_annotations(genus, json.loads(files["annotations.json"]))
    review = json.loads(files["review.json"])
    if not isinstance(review.get("records"), dict):
        raise ValueError("Expected canonical candidate review records")
    require_publishable(row["accession"] for row in review["records"].values())
    referenced = set()
    metadata = set()
    for uid, entry in review["records"].items():
        if metadata_only(uid, entry):
            metadata.add(uid)
            continue
        name = entry.get("sequence_file", "")
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Invalid review sequence path")
        if sha256(files.get(name, b"")) != entry.get("file_sha256"):
            raise ValueError("Review sequence checksum mismatch")
        referenced.add(name)
    for row in csv.DictReader(io.StringIO(files["review.tsv"].decode()), delimiter="\t"):
        if row.get("review_id") in metadata and row.get("sequence_file") == "":
            continue
        if row.get("sequence_file", "") not in referenced:
            raise ValueError("Review table references an unknown sequence")
    fasta = files["representatives.fasta"]
    records = read_fasta(fasta, genus) if fasta.strip() else {}
    if state.get("counts", {}).get("representatives") != len(records):
        raise ValueError("Candidate representative count mismatch")
    if "all_sequences.fasta" in required:
        tree_records, descriptor = tree_inputs(genus, bundle)
        if "curation_overlay" in descriptor:
            from .genus_overlay import overlay_keys
            overlay_keys(descriptor, tree_records, json.loads(files["members.json"]))
        if descriptor.get("schema") != "scanellome-candidate-tree-snapshot-v1" or descriptor.get("fasta") != "candidate_sequences.fasta":
            raise ValueError("Invalid candidate tree snapshot")
        if descriptor.get("sha256") != state["all_sequences_sha256"]:
            raise ValueError("Candidate tree snapshot checksum mismatch")
        for key in ("representatives", "published_representatives"):
            values = descriptor.get(key)
            if not isinstance(values, list) or any(not isinstance(value, str) for value in values) or values != sorted(set(values)):
                raise ValueError("Invalid candidate tree membership: " + key)
        if set(descriptor["representatives"]) != set(records):
            raise ValueError("Candidate tree representatives differ from the state")
        omissions = descriptor.get("omitted_records", [])
        if not isinstance(omissions, list) or any(not isinstance(row, dict) or not isinstance(row.get("accession"), str) for row in omissions):
            raise ValueError("Invalid candidate tree omissions")
        omitted = {row["accession"] for row in omissions}
        if set(records) - set(tree_records) - omitted:
            raise ValueError("Missing candidate representative without an omission")
        if not HASH.fullmatch(descriptor.get("published_fasta_sha256", "")):
            raise ValueError("Missing published representative baseline checksum")
        if state["counts"].get("tree_sequences") != len(tree_records):
            raise ValueError("Candidate tree sequence count mismatch")
        labels = [group_of(genus, tags) for _, tags in tree_records.values()] if genus in GROUPS else []
        if any(not isinstance(label, str) or not re.fullmatch(r"[A-Z]+", label) for label in labels):
            raise ValueError("Invalid group in candidate tree snapshot")
        groups = dict(sorted(Counter(labels).items()))
        if descriptor.get("groups") != groups:
            raise ValueError("Candidate tree groups differ from the state")
        for key in set(tree_records) & set(records):
            if tree_records[key] != records[key]:
                raise ValueError("Candidate tree sequence differs from its representative")
    return records


def tree_inputs(genus, bundle):
    if "all_sequences_sha256" not in bundle["state"]:
        return validate_legacy_records(genus, bundle), None
    data = bundle["files"]["all_sequences.fasta"]
    return (read_fasta(data, genus) if data.strip() else {}), json.loads(bundle["files"]["tree_snapshot.json"])


def validate_legacy_records(genus, bundle):
    data = bundle["files"]["representatives.fasta"]
    return read_fasta(data, genus) if data.strip() else {}


def group_of(genus, tags):
    if genus == GENERA["alpha"]:
        return {value: key for key, value in ALPHA_GROUPS.items()}.get(tags["GROUP"])
    return "NA" if tags["GROUP"] == "n/a" else tags["GROUP"]


def record_hashes(records):
    return {key: sha256(encoded(value)) for key, value in records.items()}


def validate_tree(record, genus, state, records, *, snapshot=None, group=None):
    kind = "candidate_sequences" if snapshot is not None else "candidate_representatives"
    if record.get("name") != genus or record.get("preview", {}).get("input_kind") != kind:
        raise ValueError("Expected a candidate tree with the current sequence scope")
    if record.get("preview", {}).get("group") != group:
        raise ValueError("Candidate tree group differs from the requested group")
    provenance = record.get("provenance", {})
    checksum = state["all_sequences_sha256"] if snapshot is not None else state["representatives_sha256"]
    if provenance.get("files", {}).get(provenance.get("fasta")) != checksum:
        raise ValueError("Candidate tree input checksum differs from the state")
    representatives = set(snapshot["representatives"]) if snapshot is not None else set(records)
    published = set(snapshot["published_representatives"]) if snapshot is not None else set(records)
    if snapshot is not None and provenance.get("candidate_tree") != snapshot:
        raise ValueError("Candidate tree membership baseline differs from the state")
    if record.get("version") != state["target_version"] or record.get("repVersion") != state["target_version"]:
        raise ValueError("Candidate tree version differs from the state")
    if snapshot is not None and (provenance.get("group") != group or
                                record.get("json", {}).get("meta", {}).get("scanellome", {}).get("lifecycle") != "candidate"):
        raise ValueError("Candidate tree scope metadata differs from the state")
    if record.get("n") != len(records) or record.get("r") != len(set(records) & representatives):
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
    if snapshot is not None and set(record.get("proposed_metadata", {})) != set(records):
        raise ValueError("Candidate tree annotation set differs from the accepted FASTA")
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
        if snapshot is not None:
            attrs = tips[name]["node_attrs"]
            if attrs.get("genotype", {}).get("value") != tags["GENOTYPE"]:
                raise ValueError("Candidate tree genotype differs from the accepted FASTA")
            representative = name in representatives
            if attrs.get("representative", {}).get("value") != ("Representative" if representative else "Other accession"):
                raise ValueError("Candidate representative marker differs from the state")
            expected_new = representative and name not in published
            expected_status = ("New candidate representative" if expected_new else "Published representative") if representative else "Other accession"
            if attrs.get("candidate_status", {}).get("value") != expected_status:
                raise ValueError("Candidate status differs from the published baseline")
        if genus in GROUPS:
            expected_group = group_of(genus, tags)
            if tips[name]["node_attrs"].get("group", {}).get("value") != expected_group:
                raise ValueError("Candidate tree group differs from the accepted FASTA")
    if "iqtree" in record or "aa_newick" in record:
        from .visualization.collect import canonical_fasta
        from .visualization.dual_trees import validate_pair
        from .tree_splits import annotate
        iq = record.get("iqtree", {})
        validate_pair(iq, record["newick"], record.get("aa_newick"), records, fasta=record["fasta"])
        annotate(record["newick"], dict.fromkeys(records, "NA"), record["json"]["tree"],
                 fasttree=iq.get("engine") == "FastTree")
        source = canonical_fasta({a: seq for a, (seq, _) in records.items()})
        if iq["translation"] != "protein-x" or iq["input_sha256"] != hashlib.sha256(source).hexdigest():
            raise ValueError("Tree inputs differ from the accepted snapshot")
    return comparisons(record)


def _site_header(*, review=False):
    shell = Path(__file__).with_name("visualization").joinpath("shell.html").read_text(encoding="utf-8")
    root = "../../" if review else "../"
    brand = re.search(r'<div class="brand">[^\n]+', shell)[0].replace("@@LOGO@@", root + "blue.png")
    links = re.search(r'<div class="external">.*?</div>', shell, re.S)[0]
    menu = re.search(r'<button id="menuToggle"[^>]*>(.+?)</button>', shell)[1]
    styles = shell[shell.index("header{"):shell.index(".tools,.external")]
    styles += shell[shell.index(".external{"):shell.index("\n#siteLinks{")]
    styles += """
header,header *{box-sizing:border-box}
header{font:14px/1.42 system-ui,sans-serif;color:#163249;overflow-x:auto}
header a{color:#116497}header a:hover{text-decoration:none}
header button{border:0;background:none;cursor:pointer;font-family:inherit;font-weight:560}
header button:hover{background:#ebf2f5}
header [hidden],#menuToggle{display:none}
header nav .here{font-size:13px;margin-left:5px}
header .external,#siteLinks{display:flex;align-items:center;gap:3px}
#siteLinks{position:static;inset:auto;margin:0 0 0 auto;border:0;padding:0;background:inherit;color:inherit;overflow:visible}
@media(max-width:1170px){
 header{gap:6px;padding:0 8px}
 @supports selector(:popover-open){
  #menuToggle{display:flex;margin-left:auto;min-width:36px}
  #siteLinks:not(:popover-open){display:none}
  #siteLinks:popover-open{position:fixed;top:44px;right:6px;width:min(300px,96vw);max-height:70vh;overflow:auto;padding:10px;box-shadow:0 5px 18px #10294126;border:1px solid #cedbdf;border-radius:8px;background:white}
  #siteLinks,header .external{flex-direction:column;align-items:stretch}
  header .external{padding:0;border:0}
  #reviewConnect{background:#e4f1ee;color:#065d61}
 }
}
@media(max-width:790px){
 .brand span{display:none}.brand{margin-right:0}
 header nav{gap:2px}header nav>a,header button{font-size:12px;padding-inline:6px}
}
@media(max-width:670px){
 .brand div{display:none}
 header{gap:3px;padding:0 5px}
 header nav>a:first-child{font-size:0}header nav>a:first-child::before{content:"Public";font-size:12px}
}
@media(max-width:400px){
 header{gap:1px;padding:0 3px}.brand img{width:23px}
 header nav>a{padding-inline:4px;font-size:11px}
}
"""
    index = "../index.html" if review else "index.html"
    crumb = '<span class="here">Review</span>' if review else ""
    connect = '<button id="reviewConnect" type="button" hidden>Connect GitHub</button>' if review else ""
    header = (
        f'<header>{brand}<nav aria-label="Database"><a href="{root}index.html">Published databases</a>'
        f'<a aria-current="page" href="{index}">Candidates</a>{crumb}</nav>'
        f'<button type="button" id="menuToggle" popovertarget="siteLinks" aria-label="Links and account">{menu}</button>'
        f'<div id="siteLinks" popover="auto">{connect}{links}</div></header>'
    )
    return styles, header


def _page(title, body):
    styles, header = _site_header()
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; img-src \'self\'; style-src \'unsafe-inline\'; base-uri \'none\'; form-action \'none\'">'
        '<link rel="icon" type="image/png" href="../blue.png">'
        '<title>' + escape(title) + ' - SCANellome Database</title><style>'
        'body{margin:0;color:#163249}main{font:16px/1.5 system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;overflow-x:auto}'
        'table{border-collapse:collapse;width:100%}th,td{padding:.7rem;text-align:left;border-bottom:1px solid #ccd5da}'
        'a{color:#075ca4}.notice{background:#fff3d4;padding:1rem}td{vertical-align:top}' + styles + '</style>'
        + header + '<main><h1>' + escape(title) + '</h1>' + body + '</main></html>'
    )


def _refresh_listing_header(document):
    """Refresh generated candidate listings without rebuilding their tables."""
    if '<nav aria-label="Database">' not in document:
        return document
    parts = re.search(r'<h1>([^<]+)</h1>(.*?)(?:</main>)?</html>\s*$', document, re.S)
    if not parts:
        return document
    from html import unescape
    body = parts[2].replace(" " + chr(183) + " ", " - ").replace(" " + chr(0x2022) + " ", " - ")
    return _page(unescape(parts[1]), body)


def downloads(genus, *, representatives, sequences=None, alignments="", version=None):
    prefix = genus.lower() + "/"
    links = candidate_fasta_links(genus, representatives=representatives, sequences=sequences,
                                  include_all=sequences is not None, version=version)
    snapshot = (f'<a download href="{prefix}tree_snapshot.json">Tree snapshot</a> - '
                if sequences is not None else '')
    return (links + alignments + '<br>' + snapshot +
            '<a href="' + prefix + 'review.html">Review</a> - '
            '<a download href="' + prefix + 'review.tsv">Review TSV</a> - '
            '<a href="' + prefix + 'state.json">State</a>')


def review_fasta_link(entry, raw):
    """Label the stored FASTA without changing its URL or sequence."""
    if entry.get("metadata_only"):
        return '<span>Source metadata only</span>'
    kinds = entry.get("kinds") or entry.get("kind") or []
    if isinstance(kinds, str):
        kinds = [kinds]
    label, suffix = "Sequence", "sequence"
    if "download" in kinds and "orf1" in kinds:
        label, suffix = "Downloaded sequence = extracted ORF1", "download_ORF1"
    elif "download" in kinds:
        label, suffix = "Downloaded sequence", "download"
    elif "orf1" in kinds:
        label, suffix = "Extracted ORF1", "ORF1"
    if raw:
        require_publishable((entry["accession"],))
        lines = raw.splitlines()
        if lines and lines[0].startswith(b">") and not any(line.startswith(b">") for line in lines[1:]):
            length = sum(len(b"".join(line.split())) for line in lines[1:])
            if length:
                label += f" ({length:,} nt)"
    accession = re.sub(r"[^A-Za-z0-9_.-]", "_", entry["accession"])
    href = escape(entry["sequence_file"], quote=True)
    return f'<a download="{accession}_{suffix}.fasta" href="{href}">{label}</a>'


def _review_screen(result):
    if not result:
        return ""
    status = result.get("status", "")
    label = {"signal": "Mosaic signal", "no_signal": "No signal detected",
             "incomplete": "Incomplete analysis"}.get(status, status.replace("_", " ") or "3SEQ")
    summary = escape(label)
    p = result.get("p_adjusted_screen")
    if p not in (None, ""):
        summary += f'<span>Adjusted p = <samp>{escape(str(p))}</samp></span>'
    if result.get("signal_scope"):
        summary += '<span>' + escape(result["signal_scope"].replace("_", " ").capitalize()) + '</span>'
    fields = (("triplets_tested", "Triplets tested"), ("triplets_skipped", "Triplets skipped"),
              ("batch_size", "Batch size"), ("alpha_panel", "Panel threshold"), ("version", "3SEQ version"))
    details = "".join(f'<dt>{title}</dt><dd>{escape(str(result[key]))}</dd>'
                      for key, title in fields if result.get(key) not in (None, ""))
    if not details:
        return '<div class="screen">' + summary + '</div>'
    style = ' class="signal"' if status == "signal" else ""
    return f'<details class="screen"><summary{style}>{summary}</summary><dl>{details}</dl></details>'


def _review_assignments(genus, bundle, no_hits, multiple_species):
    if not (no_hits or multiple_species) or not bundle.get("state_sha256"):
        return {}
    files, state = bundle["files"], bundle["state"]
    for name in ("members.json", "review.json", "tree_snapshot.json", "all_sequences.fasta"):
        if name not in files or sha256(files[name]) != state.get(name.split(".")[0] + "_sha256"):
            return {}
    try:
        records, _ = tree_inputs(genus, bundle)
        extras, multiple = review_sets(genus, bundle, records)
        cases = _curation_context(genus, bundle, {})["cases"]
        choices = {k: case for k, case in cases.items()
                   if case["accession"] in multiple and case["accession"] in multiple_species}
        singles = {k: v for k, v in extras.items() if k in no_hits}
        context = dict(cases=choices, no_hits={})
        if singles:
            context.update(_no_hit_context(genus, bundle, records, singles))
            context.update(bundle.get("published_choices", {}))
        return context if choices or singles else {}
    except (KeyError, TypeError, ValueError):
        return {}


def render_review(genus, bundle, no_hits=(), multiple_species=()):
    from .review_board import render

    assignments = _review_assignments(genus, bundle, no_hits, multiple_species)
    return render(genus, bundle, no_hits, multiple_species, review_fasta_link, _review_screen,
                  _site_header(review=True), assignments)


def _open_accessions_link(genus, pages, pending=None):
    """Count accessions in the review shown on Pages, never raw state counts."""
    prefix = f"candidates/{genus.lower()}/"
    unavailable = '<span title="Review count unavailable">—</span>'
    raw = (pending or {}).get(prefix + "review.json")
    if raw is None:
        if pages is None or genus not in GENERA.values():
            return unavailable
        folder = pages / prefix
        review, page = folder / "review.json", folder / "review.html"
        if any(p.is_symlink() for p in (folder.parent, folder, review, page)):
            raise ValueError("Candidate review cannot use symlinks")
        if not review.is_file() or not page.is_file():
            return unavailable
        raw = review.read_bytes()
    try:
        ledger = json.loads(raw)
        records = ledger["records"]
        if not isinstance(records, dict):
            return unavailable
        accessions = {r["accession"] for r in records.values() if r["status"] == "open"}
        for acc, watch in ledger.get("monitored", {}).items():
            row = records.get(watch.get("review_id"), {})
            if row.get("accession") == acc and row.get("status") == "validated" and acc not in ledger.get("withdrawn", {}):
                accessions.add(acc)
    except (ValueError, TypeError, KeyError, AttributeError):
        return unavailable
    if not all(isinstance(a, str) and a for a in accessions):
        return unavailable
    return f'<a href="{genus.lower()}/review.html">{len(accessions):,}</a>'


AB049607_SHA256 = "c8116d4595e75b1620fd8b08e0074dcf31f3a0e706a87ea1dad7db3dbe6a2340"


def _frame_diagnostic(genus, bundle, representatives, records, descriptor):
    """Render only the reviewed exception, outside every sequence or tree artifact."""
    accession = "AB049607"
    if genus != GENERA["alpha"] or accession in records or accession not in representatives:
        return ""
    reasons = [row.get("reason") for row in descriptor.get("omitted_records", [])
               if row["accession"] == accession]
    sequence, _ = representatives[accession]
    digest = sha256(sequence.encode())
    if reasons != ["orf1_frame"] or len(sequence) != 2219 or digest != AB049607_SHA256:
        return ""
    files = bundle["files"]
    member = json.loads(files["members.json"]).get(accession, {})
    review = json.loads(files["review.json"])
    key = review_key(accession, sequence)
    row = review["records"].get(key, {})
    decision = row.get("resolution") or {}
    monitor = review.get("monitored", {}).get(accession, {})
    if not (member.get("status") == "eligible" and member.get("representative") == accession
            and row.get("accession") == accession and row.get("status") == "validated"
            and "candidate_tree:orf1_frame" in row.get("reasons", [])
            and decision.get("action") == "accept_review" and decision.get("genus") == genus
            and decision.get("monitor") is True and monitor.get("attention") is False
            and decision.get("review_id") == monitor.get("review_id") == key
            and all(item.get("sequence_sha256") == digest for item in (member, row, monitor))):
        return ""
    triplets = " ".join(sequence[i:i + 3] for i in range(0, len(sequence), 3))
    return ('<details><summary>AB049607 NT frame view</summary>'
            '<p id="ab049607-frame">AB049607 is validated with monitoring. The terminal dash marks the incomplete '
            'triplet for display only. All 2,219 source nucleotides are unchanged. '
            'This sequence is excluded from the shared alignments and trees.</p>'
            '<code>' + escape(triplets) + '<mark>-</mark></code></details>')


def render_catalog(entries, *, pages=None, pending=None):
    rows = []
    for genus, entry in sorted(entries.items()):
        tree = "Current trees" if entry["tree_status"] == "current" and entry.get("groups") else "Current tree" if entry["tree_status"] == "current" else (
            "Previous tree: generation " + str(entry["tree_generation"])
            if entry["tree_status"] == "previous" else "Some group trees unavailable" if entry["tree_status"] == "partial" else "Tree unavailable"
        )
        links = downloads(genus, representatives=entry["representatives"], version=entry.get("target_version"),
                          sequences=entry.get("sequences") if "all_sequences_sha256" in entry else None,
                          alignments=representative_alignments.links(genus, entry, pages=pages, pending=pending))
        if genus == GENERA["alpha"] and entry.get("frame_view_state") == entry.get("state_sha256", ""):
            links += '<br><a href="alphatorquevirus.html#ab049607-frame">AB049607 NT frame view</a>'
        rows.append('<tr><td>' + escape(genus) + '</td><td>' + str(entry["generation"]) +
                    '</td><td>' + str(entry.get("sequences", entry["representatives"])) + '</td><td>' + str(entry["representatives"]) + '</td><td>' + _open_accessions_link(genus, pages, pending) +
                    '</td><td><a href="' + genus.lower() + '.html">' + tree + '</a><br>' + links + '</td></tr>')
    return _page("Candidates", '<p class="notice"><strong>Provisional - review required.</strong> One current candidate and review per genus. These files are separate from published releases.</p>'
                 '<table><thead><tr><th>Genus</th><th>Generation</th><th>Sequences</th><th>Representatives</th><th>Open accessions</th><th>Files</th></tr></thead><tbody>' +
                 "".join(rows) + '</tbody></table>')


def _existing_record(pages, genus, state, group=None):
    suffix = "-" + group.lower() if group is not None else ""
    path = pages / "candidates" / (genus.lower() + suffix + ".html")
    if not path.is_file() or path.is_symlink():
        return None
    match = re.search(r'id="payload">([^<]+)</script>', path.read_text())
    if not match:
        return None
    payload = json.loads(match[1])
    record = payload.get("sets", {}).get(genus.lower())
    if (not record or record.get("version") != state["target_version"]
            or record.get("repVersion") != state["target_version"]):
        return None
    generation = record.get("candidate_snapshot", {}).get("generation")
    if type(generation) is not int or not 0 <= generation <= state["generation"]:
        return None
    return restore_alignments(path, record)


def _annotation_context(genus, bundle):
    from .candidate_annotations import annotation_context

    try:
        return annotation_context(genus, bundle), None
    except ValueError as exc:
        return None, str(exc)


def _eligible(genus, records, members):
    return {
        acc: [group_of(genus, tags), tags["SPECIES"]]
        for acc, (seq, tags) in records.items()
        if isinstance(members.get(acc), dict) and members[acc].get("status") == "eligible"
        and members[acc].get("sequence_sha256") == sha256(seq.encode())
    }


def _curation_context(genus, bundle, records):
    files = bundle["files"]
    review = json.loads(files["review.json"])
    members = json.loads(files["members.json"])
    eligible = _eligible(genus, records, members)
    cases = {}
    for key, row in review["records"].items():
        result = row.get("recombination")
        if row["status"] != "open" or not result or "orf1" not in row.get("kinds", []):
            continue
        if result.get("sequence_sha256") != row["sequence_sha256"]:
            continue
        cases[key] = dict(accession=row["accession"], status=result["status"],
                          species=result["species"], p=result.get("p_adjusted_screen", ""))
    from .review_validation import eligible_validations
    approvals = {}
    for key, acc in eligible_validations(genus, bundle).items():
        if acc in eligible and key not in cases:
            watch = review.get("monitored", {}).get(acc)
            approvals[key] = dict(acc=acc, needs_host=False, monitored=bool(watch),
                                  attention=bool(watch and watch.get("attention")))
    return dict(schema="scanellome-candidate-curation-context-v1", genus=genus,
                state_sha256=bundle["state_sha256"], eligible=eligible, accept_reviews=approvals,
                starts={acc: [members[acc]["sequence_sha256"], len(records[acc][0]), records[acc][0][-3:]]
                        for acc in eligible},
                withdrawn=sorted(review.get("withdrawn", {})), cases=cases)


def _no_hit_context(genus, bundle, records, extras):
    lookup = bundle.get("review_lookup", {})
    hosts = {"Homo_sapiens"}
    hosts.update(row[1] for row in lookup.get("HOST", []) if len(row) == 2
                 and re.fullmatch(r"[A-Za-z0-9_-]+", row[0]) and re.fullmatch(r"[A-Za-z0-9_.-]+", row[1]))
    existing = {tags["SPECIES"].replace(genus + "_", genus + "-", 1) for _, tags in records.values()}
    existing.update(row[0] for row in lookup.get("ICTV", []) if row and row[0].startswith(genus + "-"))
    existing.update(lookup.get("reserved", []))
    existing = reserved_names(genus, existing)
    groups = {group_of(genus, tags) for _, tags in records.values()} | {"NA"}
    choices = {g: ALPHA_GROUPS[g] if genus == GENERA["alpha"] else ("n/a" if g == "NA" else g)
               for g in sorted(groups)}
    return dict(no_hits={key: review_key(key, seq) for key, seq in extras.items()}, no_hit_groups=choices,
                no_hit_species=sorted(existing), no_hit_hosts=sorted(hosts),
                no_hit_next=proposals(genus, choices, existing))


def _snapshot_pages(pages, genus, bundle, supplied, producer_commit, history=None, baseline=None, *,
                    representatives, web=False, repo=None, specimens=None):
    samples = json.loads(bundle["files"].get("samples.json", b"{}"))
    state = bundle["state"]
    records, descriptor = tree_inputs(genus, bundle)
    context, annotation_error = _annotation_context(genus, bundle)
    from . import cluster_view
    orfs = cluster_view.catalogue(genus, records, repo, snapshot=descriptor)
    curation = _curation_context(genus, bundle, records)
    projected = descriptor.get("curation_overlay", [])
    if projected:
        curation["curation_overlay"] = projected
    alerts = start_alerts.collect(records, curation["eligible"], start_alerts.known_starts(repo),
                                  json.loads(bundle["files"]["members.json"]))
    grouped = genus in GROUPS
    expected = {}
    for key, value in records.items():
        group = group_of(genus, value[1]) if grouped else None
        if grouped and (not isinstance(group, str) or not re.fullmatch(r"[A-Z]+", group)):
            raise ValueError("Invalid group in candidate snapshot")
        expected.setdefault(group, {})[key] = value
    if not grouped:
        expected.setdefault(None, {})
    if grouped:
        sources = supplied.get("groups", {}) if isinstance(supplied, dict) else {}
        if not isinstance(sources, dict) or set(sources) - set(expected):
            raise ValueError("Unexpected candidate tree group")
        if isinstance(supplied, dict) and "json" in supplied:
            raise ValueError("Expected separate group trees for this candidate")
    else:
        sources = {None: supplied}

    def snapshot(group, subset):
        return {
            "state_sha256": bundle["state_sha256"], "generation": state["generation"],
            "producer_commit": producer_commit, "all_sequences_sha256": state["all_sequences_sha256"],
            "tree_snapshot_sha256": state["tree_snapshot_sha256"], "group": group,
            "records": record_hashes(subset),
        }

    results, ready, tables = {}, {}, {}
    for group, subset in sorted(expected.items(), key=lambda item: item[0] or ""):
        tree = sources.get(group)
        error = "Tree construction has not completed for this candidate generation."
        if isinstance(tree, dict) and "json" in tree:
            tables[group] = validate_tree(tree, genus, state, subset, snapshot=descriptor, group=group)
            tree = deepcopy(tree)
            tree["candidate_snapshot"] = snapshot(group, subset)
        else:
            if isinstance(tree, dict) and tree.get("error"):
                error = str(tree["error"])
            tree = None if isinstance(tree, dict) and tree.get("iq_required") else _existing_record(pages, genus, state, group)
            prior = tree.get("candidate_snapshot", {}) if tree else {}
            if (prior.get("all_sequences_sha256") != state["all_sequences_sha256"] or
                    prior.get("tree_snapshot_sha256") != state["tree_snapshot_sha256"] or
                    prior.get("group") != group):
                tree = None
            else:
                tables[group] = validate_tree(tree, genus, state, subset, snapshot=descriptor, group=group)
        filename = genus.lower() + ("-" + group.lower() if group is not None else "") + ".html"
        result = {"group": group, "href": filename, "sequences": len(subset),
                  "representatives": len(set(subset) & set(descriptor["representatives"])),
                  "status": "current" if tree else "unavailable",
                  "tree_generation": tree["candidate_snapshot"]["generation"] if tree else None}
        if not tree:
            result["error"] = error if len(subset) >= 2 else "At least two sequences are required to build a tree."
        results[group] = result
        ready[group] = tree
    groups = [value for key, value in sorted(results.items())] if grouped else []
    files = {}
    check = None
    if grouped:
        raw = supplied.get("group_review") if isinstance(supplied, dict) else None
        if isinstance(raw, dict) and raw.get("version", state["target_version"]) != state["target_version"]:
            raise ValueError("Full candidate tree version differs from the state")
        extras, multiple = tree_review_sets(genus, bundle, records, repo=repo)
        check = group_check.assess(genus, records, descriptor, raw or {}, extras, multiple)
        if raw and ("iqtree" in raw or "aa_newick" in raw) and check["status"] != "assessed":
            engine = "FastTree" if raw.get("method") == group_check.FASTTREE_METHOD else "IQ-TREE"
            raise ValueError(f"Incompatible {engine} pair for the full candidate tree")
        check.update(generation=state["generation"], version=state["target_version"],
                     state_sha256=bundle["state_sha256"], producer_commit=producer_commit)
        prefix = "candidates/" + genus.lower() + "/group_review."
        files[prefix + "json"] = encoded(check)
        files[prefix + "tsv"] = group_check.table(check)

    pair = representative_alignments.export(
        genus, bundle, descriptor, records, ready, supplied or {}, check,
        set(extras) | set(multiple) if grouped else set(), files,
    )

    def render_current(tree, group, generation, whole_tree):
        enrich_specimens(tree, specimens, samples, history)
        enrich_tree(tree, samples, history, {key: tags["HOST"] for key, tags in tree["proposed_metadata"].items()})
        tree.pop("annotation_context", None)
        tree.pop("annotation_error", None)
        tree["curation_context"] = curation
        if grouped and extras and group is None and tree["preview"].get("whole_tree"):
            tree["curation_context"] = {**curation, **_no_hit_context(genus, bundle, records, extras)}
        if context is not None:
            tree["annotation_context"] = deepcopy(context)
            tree["annotation_context"]["hosts"] = {
                key: value for key, value in context.get("hosts", {}).items() if key in tree["proposed_metadata"]
            }
            tree["annotation_context"]["clusters"] = {
                key: value for key, value in context["clusters"].items()
                if key in tree["proposed_metadata"]
            }
        else:
            tree["annotation_error"] = annotation_error
        publication = {
            "generation": state["generation"], "tree_generation": generation, "target_version": state["target_version"],
            "state_sha256": bundle["state_sha256"], "status": "current",
            "representatives": state["counts"]["representatives"],
            "sequences": len(records), "open_review": state["counts"].get("open_review", 0),
            "groups": groups,
        }
        if whole_tree:
            publication["whole_tree"] = True
        if check is not None and group:
            from .visualization.full_tree import review_coloring
            review_coloring(tree["json"], check)
        tree["candidate_publication"] = publication
        start_alerts.attach(tree, alerts)
        mark_new_accessions(tree, baseline)
        mark_exemplars(tree, repo)
        cluster_view.attach(tree, orfs)
        return render_preview(tree, public=True, cached_comparison=tables.get(group), assets=files if web else None)

    whole_available = False
    if grouped:
        whole_path = "candidates/" + genus.lower() + "-whole.html"
        if check["status"] == "assessed":
            try:
                from .visualization.full_tree import whole_record
                full = whole_record(check, records, descriptor, state["target_version"], producer_commit)
                full["candidate_snapshot"] = snapshot(None, records)
                files[whole_path] = render_current(full, None, state["generation"], True).encode()
                whole_available = True
            except Exception as exc:
                if "iqtree" in check:
                    raise
                print(f"{genus} - full tree unavailable ({type(exc).__name__})", flush=True)
        if not whole_available:
            files[whole_path] = _page(
                genus + " full tree",
                '<p class="notice">Full tree unavailable for candidate generation ' + str(state["generation"]) +
                '.</p><p><a href="' + genus.lower() + '.html">Current candidate groups</a></p>',
            ).encode()
    download_entry = dict(state, state_sha256=bundle["state_sha256"], representative_alignments=pair,
                          representatives=state["counts"]["representatives"])
    links = downloads(genus, representatives=state["counts"]["representatives"], sequences=len(records),
                      version=state["target_version"],
                      alignments=representative_alignments.links(genus, download_entry, pending=files))
    for group, result in results.items():
        tree = ready[group]
        if tree:
            page = render_current(tree, group, result["tree_generation"], whole_available)
        else:
            title = genus + (" group " + group if group else "") + " candidate"
            back = '<p><a href="' + genus.lower() + '.html">All groups</a></p>' if grouped else ''
            page = _page(title, '<p class="notice"><strong>Provisional candidate - generation ' + str(state["generation"]) +
                         '.</strong> No compatible tree is available. The current downloads and review remain available.</p>' + back +
                         '<p>' + links + '</p><p>' + escape(result["error"]) + '</p>')
        files["candidates/" + result["href"]] = page.encode()
    count = sum(result["status"] == "current" for result in results.values())
    status = "current" if results and count == len(results) else "partial" if count else "unavailable"
    generations = [result["tree_generation"] for result in results.values() if result["tree_generation"] is not None]
    entry = {
        "generation": state["generation"], "target_version": state["target_version"],
        "state_sha256": bundle["state_sha256"], "producer_commit": producer_commit,
        "representatives_sha256": state["representatives_sha256"],
        "all_sequences_sha256": state["all_sequences_sha256"], "tree_snapshot_sha256": state["tree_snapshot_sha256"],
        "sequences": len(records), "representatives": state["counts"]["representatives"],
        "open_review": state["counts"].get("open_review", 0), "tree_status": status,
        "tree_generation": min(generations) if generations else None,
    }
    if pair:
        entry["representative_alignments"] = pair
    if grouped:
        if whole_available and extras:
            entry["no_hit_accessions"] = sorted(extras)
        if whole_available and multiple:
            entry["multiple_species_accessions"] = sorted(multiple)
        entry["groups"] = {group: results[group] for group in sorted(results)}
        rows = []
        for item in groups:
            detail = "Current tree" if item["status"] == "current" else item["error"]
            rows.append('<tr><td><a href="' + item["href"] + '">' + escape(item["group"]) + '</a></td><td>' +
                        str(item["sequences"]) + '</td><td>' + str(item["representatives"]) + '</td><td>' + escape(detail) + '</td></tr>')
        body = ('<p class="notice"><strong>Provisional - review required.</strong> Candidate generation ' + str(state["generation"]) +
                '. Each group tree includes all retained candidate sequences. New representatives and new accessions have outlined symbols.</p>')
        body += group_check.notice(check, whole_tree=whole_available)
        if projected:
            links_to_cases = ", ".join(
                f'<a href="unclassified.html?accession={escape(acc, quote=True)}&amp;embedded=1">{escape(acc)}</a>'
                for acc in projected
            )
            body += f'<p><strong>Curate Unclassified ({len(projected)})</strong> &nbsp; {links_to_cases}</p>'
        view = _frame_diagnostic(genus, bundle, representatives, records, descriptor)
        if view:
            entry["frame_view_state"] = bundle["state_sha256"]
        body += '<p>' + links + '</p>' + view
        body += '<table><thead><tr><th>Group</th><th>Sequences</th><th>Representatives</th><th>Tree</th></tr></thead><tbody>' + ''.join(rows) + '</tbody></table>'
        if not groups:
            body += '<p>No retained sequences are available for a group tree.</p>'
        files["candidates/" + genus.lower() + ".html"] = _page(genus + " candidate groups", body).encode()
    return files, entry, alerts


def review_references(repo, *, service=None, ref=None, registry=None):
    """Only advertise decisions verified against the publication's reference data."""
    from .config import REFERENCE_DECISIONS
    from .ictv_representatives import POLICY
    from .reference_decisions import accepted_references

    references = accepted_references(repo) if repo is not None else {}
    if not references or service is None:
        return references

    # The trusted publisher checkout may differ from the producer commit.
    def matches(path):
        return service.blob(ref, path.as_posix()) == (Path(repo) / path).read_bytes()

    if not registry or not matches(REFERENCE_DECISIONS) or not matches(POLICY):
        return {}
    return {
        key: row for key, row in references.items()
        if key in registry and registry[key].status == "integrated" and registry[key].in_database
        and matches(Path("src") / row["source"])
    }


def _generation_change(previous, current, previous_sha256):
    """Compare releases first. Only consecutive generations of one release must be direct relatives."""
    release = parse_version(current["target_version"])
    prior = parse_version(previous.get("target_version", current["target_version"]))
    if release != prior:
        # Pages may have skipped the last update of the previous release.
        return 1 if release > prior else -1
    change = current["generation"] - previous["generation"]
    if change == 1 and current.get("parent_state_sha256") != previous_sha256:
        raise ValueError("Candidate parent state differs from the published state")
    return change


def plan(pages, states, trees, *, latest_states, producer_commit, history=None, baselines=None, web=False,
         repo=None, service=None, specimens=None):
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
        if entry.get("tree_status") not in {"current", "previous", "partial", "unavailable"} or (
            entry.get("tree_generation") is not None and type(entry["tree_generation"]) is not int
        ):
            raise ValueError("Invalid candidate catalogue tree status")
    if specimens is None and repo is not None:
        specimens = display_index(repo)
    catalog = deepcopy(catalog)
    files = {}
    references = None
    for genus, bundle in sorted(states.items()):
        if "accepted_references" not in bundle:
            if references is None:
                references = review_references(repo)
            bundle = dict(bundle, accepted_references=references)
        records = validate_state(genus, bundle)
        current = latest_states.get(genus)
        if current is None:
            raise ValueError("Missing authoritative candidate state")
        validate_state(genus, current)
        if current["state_sha256"] != bundle["state_sha256"]:
            raise ValueError("Candidate state changed after the tree run")
        state = bundle["state"]
        old = catalog["genera"].get(genus)
        if old:
            from .review_privacy import published_parent
            parent = published_parent(pages, genus, old, state, service)
            change = _generation_change(old, state, parent)
            if change < 0 or (change == 0 and bundle["state_sha256"] != old["state_sha256"]):
                raise ValueError("An older or conflicting candidate cannot replace the published state")
        if "all_sequences_sha256" in state:
            new_files, entry, alerts = _snapshot_pages(
                pages, genus, bundle, trees.get(genus), producer_commit, history, (baselines or {}).get(genus),
                representatives=records, web=web, repo=repo, specimens=specimens
            )
            files.update(new_files)
            key = genus.lower()
            for group in set((old or {}).get("groups", {})) - set(entry.get("groups", {})):
                if not isinstance(group, str) or not re.fullmatch(r"[A-Z]+", group):
                    raise ValueError("Invalid previous candidate group")
                files["candidates/" + key + "-" + group.lower() + ".html"] = _page(
                    genus + " group " + group,
                    '<p class="notice">This group has no sequences in the current candidate snapshot.</p><p><a href="' +
                    key + '.html">Current candidate groups</a></p>',
                ).encode()
            for name in ("state.json", *state_files(state)):
                files["candidates/" + key + "/" + name] = bundle["files"][name]
            context, annotation_error = _annotation_context(genus, bundle)
            files["candidates/" + key + "/annotation_context.json"] = encoded(
                context if context is not None else {"available": False, "reason": annotation_error}
            )
            for item in json.loads(bundle["files"]["review.json"])["records"].values():
                if item.get("metadata_only"):
                    continue
                name = item["sequence_file"]
                files["candidates/" + key + "/" + name] = bundle["files"][name]
            files["candidates/" + key + "/review.html"] = render_review(
                genus, dict(bundle, review_history=history, start_alerts=alerts), entry.get("no_hit_accessions", []),
                entry.get("multiple_species_accessions", [])
            ).encode()
            catalog["genera"][genus] = entry
            continue
        hashes = record_hashes(records)
        tree = trees.get(genus)
        error = "Tree construction has not completed for this candidate generation."
        if isinstance(tree, dict) and "json" in tree:
            table = validate_tree(tree, genus, state, records)
            tree = deepcopy(tree)
            tree["candidate_snapshot"] = {
                "state_sha256": bundle["state_sha256"], "generation": state["generation"],
                "producer_commit": producer_commit, "representatives_sha256": state["representatives_sha256"],
                "records": hashes,
            }
        else:
            if isinstance(tree, dict) and tree.get("error"):
                error = str(tree["error"])
            tree = None if isinstance(tree, dict) and tree.get("iq_required") else _existing_record(pages, genus, state)
            snapshot = tree.get("candidate_snapshot", {}) if tree else {}
            prior = snapshot.get("records", {})
            if not prior or any(hashes.get(key) != value for key, value in prior.items()):
                tree = None
            else:
                prior_state = dict(state, representatives_sha256=snapshot["representatives_sha256"])
                table = validate_tree(tree, genus, prior_state, {key: records[key] for key in prior})
        status = "unavailable"
        generation = None
        if tree:
            tree.pop("annotation_context", None)
            tree.pop("annotation_error", None)
            tree.pop("curation_context", None)
            generation = tree["candidate_snapshot"]["generation"]
            status = "current" if tree["candidate_snapshot"]["representatives_sha256"] == state["representatives_sha256"] else "previous"
            tree["candidate_publication"] = {
                "generation": state["generation"], "tree_generation": generation, "target_version": state["target_version"],
                "state_sha256": bundle["state_sha256"], "status": status,
                "representatives": len(records), "open_review": state["counts"].get("open_review", 0),
            }
            samples = json.loads(bundle["files"].get("samples.json", b"{}"))
            enrich_specimens(tree, specimens, samples, history)
            enrich_tree(tree, samples, history, {k: v[1].get("HOST", "NA") for k, v in records.items()})
            mark_exemplars(tree, repo)
            page = render_preview(tree, public=True, cached_comparison=table, assets=files if web else None)
        else:
            page = _page(genus + " candidate", '<p class="notice"><strong>Provisional candidate - generation ' + str(state["generation"]) +
                         '.</strong> No compatible tree is available. The current downloads and review remain available.</p><p>' + downloads(genus, representatives=len(records), version=state["target_version"]) + '</p><p>' + escape(error) + '</p>')
        key = genus.lower()
        files["candidates/" + key + ".html"] = page.encode()
        for name in ("state.json", "representatives.fasta", "review.json", "review.tsv"):
            files["candidates/" + key + "/" + name] = bundle["files"][name]
        for entry in json.loads(bundle["files"]["review.json"])["records"].values():
            if entry.get("metadata_only"):
                continue
            name = entry["sequence_file"]
            files["candidates/" + key + "/" + name] = bundle["files"][name]
        files["candidates/" + key + "/review.html"] = render_review(genus, dict(bundle, review_history=history)).encode()
        catalog["genera"][genus] = {
            "generation": state["generation"], "target_version": state["target_version"],
            "state_sha256": bundle["state_sha256"], "producer_commit": producer_commit,
            "representatives_sha256": state["representatives_sha256"],
            "representatives": len(records), "open_review": state["counts"].get("open_review", 0),
            "tree_status": status, "tree_generation": generation,
        }
    files["candidates/catalog.json"] = encoded(catalog)
    files["candidates/index.html"] = render_catalog(catalog["genera"], pages=pages, pending=files).encode()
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
    for name in state_files(state):
        content = service.blob(ref, prefix + name)
        if content is None:
            raise ValueError("Missing committed candidate file: " + prefix + name)
        files[name] = content
    for uid, entry in json.loads(files["review.json"]).get("records", {}).items():
        if metadata_only(uid, entry):
            continue
        name = entry.get("sequence_file", "")
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Invalid committed review sequence path")
        content = service.blob(ref, prefix + name)
        if content is None:
            raise ValueError("Missing committed review sequence")
        files[name] = content
    result = {"state": state, "files": files, "state_sha256": sha256(raw)}
    validate_state(genus, result)
    result["tree_ignored"] = committed_ignores(service, ref, genus, result)
    return result


def publish_candidates(repo, bundle, producer_commit, api=None, *, genera=None, dry_run=True,
                       allow_superseded=False):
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
        group = record.get("preview", {}).get("group")
        if name not in GENERA.values():
            raise ValueError("Unexpected candidate tree genus")
        if group is not None:
            if name not in GROUPS or not isinstance(group, str) or not re.fullmatch(r"[A-Z]+", group):
                raise ValueError("Unexpected candidate tree group")
            target = trees.setdefault(name, {"groups": {}})
            if "groups" not in target or group in target["groups"]:
                raise ValueError("Unexpected or duplicate candidate tree")
            target["groups"][group] = record
        else:
            if name in trees:
                raise ValueError("Unexpected or duplicate candidate tree")
            trees[name] = record
    summary = bundle / "summary.json"
    if summary.is_file():
        for item in json.loads(summary.read_bytes()).get("exports", []):
            name, group = item.get("genus"), item.get("group")
            if name not in GENERA.values() or item.get("status") == "ready":
                continue
            error = {"error": str(item.get("error", "Tree construction has not completed."))}
            if item.get("unit"):
                error["iq_required"] = True
            if group is None:
                trees.setdefault(name, error)
            elif name in GROUPS and isinstance(group, str) and re.fullmatch(r"[A-Z]+", group):
                target = trees.setdefault(name, {"groups": {}})
                if "groups" in target:
                    target["groups"].setdefault(group, error)
    if genera is None:
        genera = [row["genus"] for row in json.loads(summary.read_bytes())["exports"]] if summary.is_file() else list(trees)
    genera = list(dict.fromkeys(genera))
    if not genera or any(genus not in GENERA.values() for genus in genera):
        raise ValueError("Select configured candidate genera")
    states = {genus: _state_at(service, producer_commit, genus) for genus in genera}
    if any(value is None for value in states.values()):
        raise ValueError("Producer commit does not contain the candidate state")
    for state in states.values():
        service.git("merge-base", "--is-ancestor", state["state"]["base_commit"], producer_commit)

    def authoritative(*, filter_newer=False):
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
        service.git("merge-base", "--is-ancestor", producer_commit, "origin/dev")
        latest = {}
        for genus, source in states.items():
            current = _state_at(service, "origin/dev", genus)
            if current and current["state_sha256"] == source["state_sha256"]:
                # Ignore/Restore commits can change the full tree without touching state.json.
                if current.get("tree_ignored") != source.get("tree_ignored"):
                    if filter_newer:
                        continue
                    raise ValueError("Ignored review tips changed before publication")
                latest[genus] = current
                continue
            if filter_newer and current:
                if _generation_change(source["state"], current["state"], source["state_sha256"]) > 0:
                    continue
            raise ValueError("Candidate state changed before publication")
        return latest

    # Filter once under the publication lock. Any later change must abort the prepared commit.
    latest = authoritative(filter_newer=allow_superseded)
    superseded = [name for name in genera if name not in latest]
    if superseded:
        message = "Newer candidates on dev. Superseded results omitted for " + ", ".join(superseded) + "."
        if not latest:
            message += " No candidate pages published."
        print("::warning::" + message)
        if os.getenv("GITHUB_STEP_SUMMARY"):
            with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary_file:
                summary_file.write("### Superseded tree results\n\n" + message + "\n")
        genera = list(latest)
        states = {name: states[name] for name in genera}
        trees = {name: tree for name, tree in trees.items() if name in states}
        if not genera and not dry_run:
            return None
    host_rows = list(csv.reader(io.StringIO(
        (service.blob(producer_commit, "src/lookUpTable/HOST.csv") or b"").decode("utf-8-sig"))))
    registry_data = service.blob(producer_commit, "src/accessions.tsv")
    registry = parse_registry(registry_data) if registry_data is not None else None
    references = review_references(repo, service=service, ref=producer_commit, registry=registry)
    for genus, bundle_state in states.items():
        bundle_state["review_lookup"] = {"HOST": host_rows}
        bundle_state["accepted_references"] = references
        if registry is not None:
            bundle_state["review_registry"] = registry
        if genus in GROUPS and "all_sequences_sha256" in bundle_state["state"]:
            if any(row.get("status") == "open" and row.get("reasons") == ["no_hit"]
                   for row in json.loads(bundle_state["files"]["review.json"])["records"].values()):
                bundle_state["review_lookup"]["ICTV"] = list(csv.reader(io.StringIO(
                    (service.blob(producer_commit, "src/lookUpTable/ICTV.csv") or b"").decode("utf-8-sig"))))
                bundle_state["review_lookup"]["reserved"] = sorted(committed_names(genus, producer_commit, service.git))
            version = bundle_state["state"]["target_version"]
            if isinstance(version, str) and re.fullmatch(r"20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?", version):
                path = bundle / (genus + "_" + version) / "group_review.json"
                if not path.parent.is_symlink():
                    source = trees.setdefault(genus, {"groups": {}})
                    source["group_review"] = group_check.read_check(path)
                    source["whole_alignments"] = representative_alignments.read_whole(path.parent, source["group_review"])
    baselines = {
        name: published_accessions(repo, name, json.loads(candidate["files"]["tree_snapshot.json"]), producer_commit)
        for name, candidate in states.items() if "tree_snapshot.json" in candidate["files"]
    }

    from .unclassified import CandidateDownload
    pending = CandidateDownload(service)

    def planner(pages):
        current = pages / "candidates/catalog.json"
        if current.is_file():
            for genus, prior in json.loads(current.read_bytes()).get("genera", {}).items():
                if genus in states:
                    service.git("merge-base", "--is-ancestor", prior["producer_commit"], producer_commit)
        from .backfill_samples import read_table
        verified_states = authoritative()
        specimens = pending.specimens()
        files = plan(pages, states, trees, latest_states=verified_states, producer_commit=producer_commit,
                     history=read_table(repo), baselines=baselines, web=True, repo=repo,
                     service=service, specimens=specimens)
        from . import taxonomic_review
        taxonomic_review.attach(pages, files, repo, service=service, states=states, specimens=specimens)
        return pending.plan(pages, files, specimens=specimens)

    def before_push(_pages):
        authoritative()
        pending.verify()

    if dry_run:
        return {"genera": genera, "states": {genus: item["state_sha256"] for genus, item in latest.items()}, "producer_commit": producer_commit}
    if api is None:
        raise ValueError("A GitHub client is required to publish candidate pages")
    return service.commit_pages(api, planner, "Update candidate trees - " + ", ".join(genera), before_push=before_push)
