"""Attach descriptive metadata to displayed tips without changing the underlying snapshot."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import re

from .specimen_store import TABLE, decode_specimens
from .unclassified import SOURCES, add_sources, local_reader


def display_index(root=None, *, read=None):
    if read is None:
        if root is None:
            return {}
        read = local_reader(root)
    index = decode_specimens(read(TABLE.as_posix()))
    if not index:
        return {}
    tagged = [{"version": key} for key in index]
    add_sources(tagged, read(SOURCES))
    for entry in tagged:
        if "study" not in entry:
            continue
        doi = entry["study"]["doi"]
        refs = index[entry["version"]]["references"]
        match = next((ref for ref in refs if ref["doi"].casefold() == doi.casefold()), None)
        if match:
            match["curated"] = True
        else:
            refs.append(dict(kind="study", title="Linked study", authors=[], journal="", doi=doi,
                             pubmed="", consortium="", submission_date=""))
    return index


def enrich_specimens(record, specimens, samples=None, history=None):
    """Prefer an exact tip version, then one candidate version or the verified historical version."""
    if specimens is None:
        return
    versions = defaultdict(set)
    for version in samples or {}:
        if "." in version:
            versions[version.partition(".")[0]].add(version)
    data = record["json"]
    stack = [data["tree"]]
    references = {}
    has_type = False
    while stack:
        tip = stack.pop()
        if tip.get("children"):
            stack.extend(tip["children"])
            continue
        attrs, key = tip["node_attrs"], tip["name"]
        for field in ("sample_type", "specimen_version", "isolation_source", "tissue_type",
                      "biosample", "bioproject", "biosample_source", "biosample_tissue", "specimen_ref_ids"):
            attrs.pop(field, None)
        if "." in key:
            version = key
        elif key in versions:
            version = next(iter(versions[key])) if len(versions[key]) == 1 else None
        else:
            version = (history or {}).get(key, {}).get("accession_version")
            if version and version.partition(".")[0] != key:
                continue
        source = specimens.get(version)
        if not source:
            continue
        attrs["specimen_version"] = {"value": version}
        if source["sample_type"]:
            attrs["sample_type"] = {"value": source["sample_type"]}
            has_type = True
        for name in ("isolation_source", "tissue_type", "biosample", "bioproject", "biosample_source", "biosample_tissue"):
            if source.get(name):
                separator = " " if name in ("biosample", "bioproject") else " | "
                attrs[name] = {"value": separator.join(source[name])}
        identifiers = []
        for ref in source["references"]:
            digest = sha256(json.dumps(ref, sort_keys=True).encode()).hexdigest()[:24]
            references[digest] = ref
            if digest not in identifiers:
                identifiers.append(digest)
        if identifiers:
            attrs["specimen_ref_ids"] = {"value": " ".join(identifiers)}
    data.pop("specimen_references", None)
    if references:
        data["specimen_references"] = references
    meta = data["meta"]
    if "colorings" in meta or has_type:
        meta["colorings"] = [c for c in meta.get("colorings", []) if c["key"] != "sample_type"]
    if "filters" in meta or has_type:
        meta["filters"] = [k for k in meta.get("filters", []) if k != "sample_type"]
    if has_type:
        meta["colorings"].append({"key": "sample_type", "title": "Sample type", "type": "categorical"})
        meta["filters"].append("sample_type")


def reference_link(page, available, *, public=False):
    """Keep one link to the citation table when a catalogue is rebuilt in place."""
    page = re.sub(r'<p id="specimen-credit".*?</p>', '', page, flags=re.S)
    if not available:
        return page
    if public:
        link = ('<p id="specimen-credit" style="text-align:center"><a style="color:white;text-decoration:underline" '
                'href="phylogeny/references.html">References &amp; acknowledgements</a></p>')
        return page.replace('<footer class="curationCredit">', link + '<footer class="curationCredit">', 1)
    link = ('<p id="specimen-credit"><a href="references.html">References &amp; acknowledgements</a>'
            ' &nbsp; <a download href="metadata.tsv">Sample metadata (TSV)</a></p>')
    return page.replace("</h1>", "</h1>" + link, 1)


def _candidate_records(pages, files):
    from .config import GENERA
    folder = Path(pages) / "candidates"
    slugs = {name.lower() for name in GENERA.values()}
    names = {p.name for p in folder.glob("*.html")}
    names.update(n[11:] for n in files if n.startswith("candidates/"))
    for name in sorted(names):
        match = re.fullmatch(r"([a-z]+)(?:-[a-z]+)?\.html", name)
        if not match or match[1] not in slugs:
            continue
        path = folder / name
        if path.is_symlink() or folder.is_symlink():
            raise ValueError("Unexpected link to a candidate page")
        content = files.get("candidates/" + name)
        if content is None:
            content = path.read_bytes()
        embedded = re.search(rb'<script type="application/json" id="payload">([^<]+)</script>', content)
        if embedded:
            yield json.loads(embedded[1])["sets"][match[1]]


def candidate_references(pages, files, unclassified_rows, index):
    from .specimen_report import report_files
    def records():
        yield from _candidate_records(pages, files)
        tips = []
        for row in unclassified_rows:
            if row["version"] not in index:
                continue
            attrs = {}
            edits = (row.get("current") or {}).get("metadata") or {}
            original = row.get("original") or {}
            for field in ("country", "host", "date", "isolate"):
                value = edits.get(field) or original.get(field)
                if value is None:
                    value = row.get(field)
                if value:
                    attrs["collection_date" if field == "date" else field] = {"value": value}
            tips.append({"name": row["version"], "node_attrs": attrs})
        if tips:
            record = {"name": "Unclassified", "json": {"meta": {}, "tree": {"children": tips}}}
            enrich_specimens(record, index)
            yield record
    if not index and not (Path(pages) / "candidates/references.html").is_file():
        return
    reports = report_files(records(), "candidates") if index else {}
    files.update(reports)
    key = "candidates/index.html"
    path = Path(pages) / key
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Invalid candidate catalogue link")
    if key in files or path.is_file():
        page = files[key].decode() if key in files else path.read_text(encoding="utf-8")
        files[key] = reference_link(page, bool(reports)).encode()
