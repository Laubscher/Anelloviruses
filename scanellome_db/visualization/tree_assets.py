"""Versioned Pages assets for on-demand tree details."""

import base64
import gzip
import hashlib
import json
import re


def _descriptor(stem, name, data):
    digest = hashlib.sha256(data).hexdigest()
    return {"url": f"data/{stem}/{name}.bin?v={digest[:16]}", "sha256": digest}


def _asset(page, name, ref, files=None):
    path = page.parent / "data" / page.stem / (name + ".bin")
    if not re.fullmatch(r"[a-z]+(?:-[a-z]+)?", page.stem):
        raise ValueError("Invalid tree page name")
    if any(p.is_symlink() for p in (path, path.parent, path.parent.parent, page.parent)):
        raise ValueError("Unexpected link in tree assets")
    data = path.read_bytes() if files is None else files[path.relative_to(page.parent.parent).as_posix()]
    if ref != _descriptor(page.stem, name, data):
        raise ValueError(f"Invalid tree asset for {page.name} - {name}")
    return data


def restore_alignments(page, record, files=None):
    """Read both standalone HTML and published Pages records."""
    for name in ("aa", "codons"):
        ref = record.get("fasta", {}).get(name)
        if isinstance(ref, dict):
            data = _asset(page, name, ref, files)
            record["fasta"][name] = base64.b64encode(data).decode("ascii")
    return record


def cached_comparison(page, document, key, *, web):
    previous = re.search(r'<script type="application/json" id="comparison-data">([^<]+)</script>', document)
    if not previous:
        return None
    return _cached_table(page, json.loads(previous[1]).get(key), web, "changes-")


def cached_protein_comparison(page, document, newick, *, web):
    """Reuse the AA table only for the original paired topology of this page."""
    previous = re.search(r'<script type="application/json" id="iq-aa">([^<]+)</script>', document)
    if not previous:
        return None
    data = json.loads(previous[1])
    if data.get("newick") != newick:
        return None
    return _cached_table(page, data.get("comparison"), web, "changes-aa-")


def _cached_table(page, value, web, prefix):
    if isinstance(value, str) and re.fullmatch(r"H4sI[A-Za-z0-9+/]+={0,2}", value):
        return value
    if web and isinstance(value, dict) and isinstance(value.get("parts"), list):
        for i, ref in enumerate(value["parts"]):
            _asset(page, f"{prefix}{i}", ref)
        return value
    return None


def prepare_assets(files, section, stem, record, comparison, *, prefix="changes-"):
    def write(name, raw):
        files[f"{section}/data/{stem}/{name}.bin"] = raw
        return _descriptor(stem, name, raw)

    alignments = {
        name: write(name, base64.b64decode(record["fasta"][name], validate=True))
        for name in ("aa", "codons")
    }
    brief = dict(record, fasta=alignments)
    if isinstance(comparison, dict):
        return brief, comparison

    table = json.loads(gzip.decompress(base64.b64decode(comparison, validate=True)))
    summary, parts = {}, []
    nodes, gaps = {}, {}
    size = 0

    def flush():
        raw = json.dumps({"nodes": nodes, "gaps": gaps}, separators=(",", ":")).encode()
        parts.append(write(f"{prefix}{len(parts)}", gzip.compress(raw, compresslevel=6, mtime=0)))
        nodes.clear()
        gaps.clear()

    for key, row in table["nodes"].items():
        if key == table["root"]:
            continue
        counts = [len(calls) if sites else None for pair in row for sites, calls in pair]
        summary[key] = [len(parts), *counts]
        nodes[key] = row
        if key in table["gaps"]:
            gaps[key] = table["gaps"][key]
        size += len(json.dumps([key, row, gaps.get(key)], separators=(",", ":")))
        if size >= 512 * 1024:
            flush()
            size = 0
    if nodes:
        flush()
    return brief, {"root": table["root"], "columns": table["columns"], "summary": summary, "parts": parts}


def obsolete_assets(checkout, files):
    """Remove only verified assets no longer linked by a replaced tree page."""
    removed = set()
    for name, content in files.items():
        if not re.fullmatch(r"(?:phylogeny|candidates)/[a-z]+(?:-[a-z]+)?\.html", name):
            continue
        page = checkout / name
        if not page.is_file() or not (page.parent / "data" / page.stem).is_dir():
            continue
        refs = re.compile(rb'"url":"data/' + page.stem.encode() +
                          rb'/(aa|codons|changes-(?:aa-)?\d+)\.bin\?v=([0-9a-f]{16})","sha256":"([0-9a-f]{64})"')
        live = {item[0] for item in refs.findall(content)}
        for label, prefix, digest in refs.findall(page.read_bytes()):
            if label in live or not digest.startswith(prefix):
                continue
            path = f"data/{page.stem}/{label.decode()}.bin"
            ref = {"url": path + "?v=" + prefix.decode(), "sha256": digest.decode()}
            relative = f"{page.parent.name}/{path}"
            if relative not in files and (checkout / relative).is_file():
                _asset(page, label.decode(), ref)
                removed.add(relative)
    return removed
