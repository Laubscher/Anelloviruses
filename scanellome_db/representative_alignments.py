"""Download the representative rows of the shared candidate MAFFT alignment."""

import base64
import gzip
import hashlib
from html import escape
import io
from itertools import compress
from pathlib import Path
import re
import shutil

from .core import accession, records

SOURCES = {"aa": "aligned-aa.fasta", "nt": "aligned-codons.fasta"}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def copy_whole(pair, output, report):
    """Carry alignment files in the workflow artifact, outside the public report."""
    for key, name in SOURCES.items():
        src = pair / name
        if src.is_symlink() or _sha(src.read_bytes()) != report["iqtree"]["alignment_sha256"][key]:
            raise ValueError("Whole candidate alignment checksum mismatch")
        shutil.copyfile(src, output / name)
    report["shared_alignment"] = True


def read_whole(directory, report):
    if report.get("shared_alignment") is not True:
        return None
    data = {}
    for key, name in SOURCES.items():
        path = directory / name
        if path.is_symlink() or not path.is_file():
            raise ValueError("Missing whole candidate alignment")
        data[key] = path.read_bytes()
    return data


def _rows(raw, keys, selected):
    from Bio.SeqIO.FastaIO import SimpleFastaParser

    seen, rows = set(), {}
    width = None
    for key, seq in SimpleFastaParser(io.StringIO(raw.decode("ascii"))):
        if key in seen or key not in keys or not seq or (width is not None and len(seq) != width):
            raise ValueError("Invalid shared alignment rows")
        seen.add(key)
        width = len(seq)
        if key in selected:
            rows[key] = seq.upper()
    if seen != keys:
        raise ValueError("Incomplete shared alignment")
    return rows


def _path(genus, key):
    return f"candidates/{genus.lower()}/representatives-{key}.fasta"


def build(genus, bundle, descriptor, keys, data, iq, files):
    """Subset a single genus-wide alignment, preserving the FASTA names and order."""
    from .visualization.protein import translate_preview

    source = bundle["files"]["representatives.fasta"]
    reps = {accession(h): (h, seq) for h, seq in records(source.decode("utf-8"))}
    omitted = set(reps) - keys
    if omitted - {row["accession"] for row in descriptor.get("omitted_records", [])}:
        raise ValueError("Missing representative in shared alignment")
    selected = reps.keys() - omitted
    if not selected:
        return None
    rows = {}
    for key in SOURCES:
        if _sha(data[key]) != iq["alignment_sha256"][key]:
            raise ValueError("Candidate alignment checksum mismatch")
        rows[key] = _rows(data[key], keys, selected)
    width = len(next(iter(rows["aa"].values())))
    keep = bytearray(width)
    for acc in selected:
        aa, nt = rows["aa"][acc], rows["nt"][acc]
        peptide, coding, _ = translate_preview(reps[acc][1], acc)
        if (len(nt) != 3 * width or aa.replace("-", "") != peptide or nt.replace("-", "") != coding
                or any(not nt.startswith("---", 3 * i) for i, c in enumerate(aa) if c == "-")):
            raise ValueError("Invalid representative codon projection for " + acc)
        for i, c in enumerate(aa):
            if c != "-":
                keep[i] = 1
    # Remove all-gap sites from both projections together.
    masks = {"aa": keep, "nt": bytes(v for flag in keep for v in (flag,) * 3)}
    manifest = dict(state_sha256=bundle["state_sha256"], representatives_sha256=_sha(source),
                    count=len(selected), omitted=sorted(omitted), sha256={})
    for key, mask in masks.items():
        content = "".join(f">{header}\n{''.join(compress(rows[key][acc], mask))}\n"
                          for acc, (header, _) in reps.items() if acc in selected).encode("utf-8")
        files[_path(genus, key)] = content
        manifest["sha256"][key] = _sha(content)
    return manifest


def export(genus, bundle, descriptor, retained, ready, supplied, check, extras, files):
    if check and check.get("status") == "assessed" and supplied.get("whole_alignments") is not None:
        return build(genus, bundle, descriptor, retained.keys() | extras, supplied["whole_alignments"],
                     check["iqtree"], files)
    # Never concatenate independently aligned groups.
    if len(ready) != 1:
        return None
    tree = next(iter(ready.values()))
    if not tree or "iqtree" not in tree:
        return None
    data = {key: gzip.decompress(base64.b64decode(tree["fasta"][label], validate=True))
            for key, label in (("aa", "aa"), ("nt", "codons"))}
    return build(genus, bundle, descriptor, set(retained), data, tree["iqtree"], files)


def links(genus, entry, *, pages=None, pending=None):
    info = entry.get("representative_alignments")
    version = entry.get("target_version", "")
    if (not isinstance(info, dict) or info.get("state_sha256") != entry.get("state_sha256")
            or info.get("representatives_sha256") != entry.get("representatives_sha256")
            or not isinstance(version, str) or not re.fullmatch(r"20\d{2}\.\d+(?:\.rc\d+)?", version)):
        return ""
    result = []
    for key in SOURCES:
        name = _path(genus, key)
        raw = (pending or {}).get(name)
        if raw is None and pages is not None:
            path = Path(pages) / name
            if not path.is_file() or path.resolve() != path.absolute():
                return ""
            raw = path.read_bytes()
        if not raw or _sha(raw) != info.get("sha256", {}).get(key):
            return ""
        label = key.upper()
        filename = f"{genus}_{version}_representatives_{label}.fasta"
        result.append(f'<a download="{escape(filename)}" href="{escape(name.removeprefix("candidates/"))}" '
                      f'aria-label="{escape(genus)} representative alignment {label}">{label}</a>')
    text = '<br>Representative alignments (FASTA) ' + " / ".join(result)
    if info.get("omitted"):
        omitted = escape(", ".join(info["omitted"]))
        text += (f' <small>({int(info["count"]):,}/{int(entry["representatives"]):,} aligned, '
                 f'<a href="{escape(genus.lower())}/tree_snapshot.json">omitted {omitted}</a>)</small>')
    return text
