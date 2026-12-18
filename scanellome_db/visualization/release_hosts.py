"""Resolve display metadata for tips already present in a public tree."""

import csv
import hashlib
import json
from pathlib import Path

from ..config import genus_directories
from ..metadata import species_name
from ..publication import read_fasta
from ..sample_metadata import MISSING, validate_samples
from .sample_info import enrich_tree


def _host(label):
    label = label.strip()
    if not label.isprintable() or "<" in label or ">" in label:
        return "NA"
    return "NA" if label.casefold() in MISSING else label


def _status(value):
    return {"true": "True", "false": "False"}.get(value.strip().casefold(), "NA")


def _ictv_table(src, genus):
    table = src / "lookUpTable/ICTV.csv"
    if src.is_symlink() or table.parent.is_symlink() or table.is_symlink() or not table.is_file():
        return {}
    statuses = {}
    try:
        with table.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.reader(stream):
                if not row:
                    continue
                name = species_name(genus, row[0].strip())
                if not name.startswith(genus + "_"):
                    continue
                value = _status(row[1]) if len(row) == 2 else "NA"
                if statuses.setdefault(name, value) != value:
                    statuses[name] = "NA"
    except (OSError, UnicodeError, csv.Error):
        return {}
    return statuses


def _codes(src):
    table = src / "lookUpTable/HOST.csv"
    if table.is_symlink() or table.parent.is_symlink() or not table.is_file():
        return {}
    codes = {}
    with table.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.reader(stream):
            if len(row) == 2 and row[0]:
                code, host = row[0], _host(row[1])
                if codes.setdefault(code, host) != host:
                    codes[code] = "NA"
    return codes


def _individual_hosts(src, genus, missing):
    if not missing or src.is_symlink():
        return {}
    try:
        roots = genus_directories(src, genus)
    except ValueError:
        return {}
    codes = _codes(src)
    hosts = {}
    for root in roots:
        for path in root.glob("*/*.fasta"):
            key, suffix, code = path.stem.partition(".")
            if key not in missing or path.is_symlink() or path.parent.is_symlink() or not path.is_file():
                continue
            try:
                with path.open(encoding="utf-8-sig") as stream:
                    header = stream.readline().strip().split(",")
            except (OSError, UnicodeError):
                continue
            if header[0] != ">" + key:
                continue
            labels = [_host(part[5:]) for part in header[1:] if part.startswith("HOST=")]
            if len(labels) > 1:
                continue
            host = codes.get(code, "NA") if suffix else "Homo_sapiens"
            if labels:
                host = labels[0]
            if hosts.setdefault(key, host) != host:
                hosts[key] = "NA"
    return hosts


def _samples(repo, genus, version, published, tips):
    folder = repo / "candidates" / genus
    manifest, samples = folder / "state.json", folder / "samples.json"
    if not published or any(p.is_symlink() for p in (folder.parent, folder, manifest, samples)):
        return {}
    if not manifest.is_file() or not samples.is_file():
        return {}
    try:
        state = json.loads(manifest.read_bytes())
        if (not isinstance(state, dict) or state.get("schema") != "scanellome-candidate-state-v1"
                or state.get("genus") != genus or state.get("target_version") != version
                or state.get("representatives_sha256") != hashlib.sha256(published).hexdigest()):
            return {}
        data = samples.read_bytes()
        if state.get("samples_sha256") != hashlib.sha256(data).hexdigest():
            return {}
        rows = validate_samples(json.loads(data))
    except (OSError, ValueError, RecursionError):
        return {}
    return {key: {"country": row["country"], "collection_date": row["collection_date"]}
            for key, row in rows.items() if key in tips or key.partition(".")[0] in tips}


def enrich_public(repo, record, history, release=None):
    repo = Path(repo)
    genus = record["name"]
    tips, pending = {}, [record["json"]["tree"]]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            tips[node["name"]] = node["node_attrs"]
    path = repo / "FASTA" / f"{genus}_{record['repVersion']}.fasta"
    published, rows = b"", {}
    if path.is_file() and not path.is_symlink() and not path.parent.is_symlink():
        published = path.read_bytes()
        rows = read_fasta(published, genus, strict=False)
    elif release and release["genus"] == genus and release["version"] == record["repVersion"]:
        published, rows = release.get("data", b""), release.get("records", {})
    hosts = {key: _host(tags["HOST"]) for key, (_, tags) in rows.items() if key in tips and "HOST" in tags}
    hosts.update(_individual_hosts(repo / "src", genus, tips.keys() - hosts.keys()))
    samples = _samples(repo, genus, record["version"], published, tips)
    statuses = _ictv_table(repo / "src", genus)
    if hosts or samples or statuses or any(
        key in rows or "ictv" in attrs or key.partition(".")[0] in history for key, attrs in tips.items()
    ):
        for key, attrs in tips.items():
            tags = rows[key][1] if key in rows else {}
            label = species_name(genus, attrs["species"]["value"])
            name = label if label.startswith(genus + "_") else genus + "_" + label
            value = _status(tags["ICTV"]) if "ICTV" in tags else statuses.get(name, "NA")
            attrs["ictv"] = {"value": value}
        enrich_tree(record, samples=samples, history=history, hosts=hosts)
