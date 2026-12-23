"""Resolve display metadata for tips already present in a public tree."""

import csv
import hashlib
import json
from pathlib import Path

from ..config import genus_directories
from ..metadata import group_name, individual_accession, species_name
from ..publication import read_fasta
from ..sample_metadata import MISSING, validate_samples
from .sample_info import enrich_tree, mark_exemplars


def _label(label):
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
                code, host = row[0], _label(row[1])
                if codes.setdefault(code, host) != host:
                    codes[code] = "NA"
    return codes


def _individual_metadata(src, genus, missing):
    if not missing or src.is_symlink():
        return {}, {}
    try:
        roots = genus_directories(src, genus)
    except ValueError:
        return {}, {}
    codes = _codes(src)
    hosts, genotypes = {}, {}
    for root in roots:
        for path in root.glob("*/*.fasta"):
            key = individual_accession(genus, path)
            _, suffix, code = path.stem.partition(".")
            if key not in missing or path.is_symlink() or path.parent.is_symlink() or not path.is_file():
                continue
            try:
                with path.open(encoding="utf-8-sig") as stream:
                    header = stream.readline().strip().split(",")
            except (OSError, UnicodeError):
                continue
            if header[0] != ">" + key:
                continue
            values = [_label(part[9:]) for part in header[1:] if part.startswith("GENOTYPE=")]
            if values:
                value = values[0] if len(values) == 1 else "NA"
                if genotypes.setdefault(key, value) != value:
                    genotypes[key] = "NA"
            labels = [_label(part[5:]) for part in header[1:] if part.startswith("HOST=")]
            if len(labels) > 1:
                continue
            host = codes.get(code, "NA") if suffix else "Homo_sapiens"
            if labels:
                host = labels[0]
            if hosts.setdefault(key, host) != host:
                hosts[key] = "NA"
    return hosts, genotypes


def _snapshot_data(repo, genus, version, published, tips):
    folder = repo / "candidates" / genus
    manifest = folder / "state.json"
    if not published or any(p.is_symlink() for p in (folder.parent, folder, manifest)) or not manifest.is_file():
        return {}, {}
    try:
        state = json.loads(manifest.read_bytes())
        if (not isinstance(state, dict) or state.get("schema") != "scanellome-candidate-state-v1"
                or state.get("genus") != genus or state.get("target_version") != version
                or state.get("representatives_sha256") != hashlib.sha256(published).hexdigest()):
            return {}, {}
    except (OSError, ValueError, RecursionError):
        return {}, {}

    def verified(name, checksum):
        path = folder / name
        if checksum in state and not path.is_symlink() and path.is_file():
            data = path.read_bytes()
            if hashlib.sha256(data).hexdigest() == state[checksum]:
                return data
        return None

    samples, genotypes = {}, {}
    try:
        data = verified("samples.json", "samples_sha256")
        if data:
            rows = validate_samples(json.loads(data))
            samples = {key: {field: row[field] for field in ("country", "collection_date", "isolate") if field in row}
                       for key, row in rows.items() if key in tips or key.partition(".")[0] in tips}
    except (OSError, ValueError, RecursionError):
        pass
    try:
        data = verified("all_sequences.fasta", "all_sequences_sha256")
        if data:
            for key, (_, tags) in read_fasta(data, genus).items():
                if key not in tips:
                    continue
                attrs = tips[key]
                species = attrs["species"]["value"].removeprefix(genus + "_")
                group = attrs.get("group", {}).get("value")
                if group is not None and tags["GROUP"] != group_name(genus, f"db_{genus}-{group}"):
                    continue
                if tags["SPECIES"].removeprefix(genus + "_") == species:
                    genotypes[key] = _label(tags["GENOTYPE"])
    except (OSError, ValueError):
        pass
    return samples, genotypes


def enrich_public(repo, record, history, release=None, *, specimens=None):
    repo = Path(repo)
    genus = record["name"]
    mark_exemplars(record, repo)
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
    hosts = {key: _label(tags["HOST"]) for key, (_, tags) in rows.items() if key in tips and "HOST" in tags}
    samples, genotypes = _snapshot_data(repo, genus, record["version"], published, tips)
    from ..specimen_view import display_index, enrich_specimens
    enrich_specimens(record, display_index(repo) if specimens is None else specimens, samples, history)
    genotypes.update({key: _label(tags["GENOTYPE"]) for key, (_, tags) in rows.items()
                      if key in tips and "GENOTYPE" in tags})
    missing = tips.keys() - (hosts.keys() & genotypes.keys())
    src_hosts, src_genotypes = _individual_metadata(repo / "src", genus, missing)
    hosts = src_hosts | hosts
    genotypes = src_genotypes | genotypes
    statuses = _ictv_table(repo / "src", genus)
    if hosts or samples or genotypes or statuses or any(
        key in rows or "ictv" in attrs or key.partition(".")[0] in history for key, attrs in tips.items()
    ):
        for key, attrs in tips.items():
            tags = rows[key][1] if key in rows else {}
            label = species_name(genus, attrs["species"]["value"])
            name = label if label.startswith(genus + "_") else genus + "_" + label
            value = _status(tags["ICTV"]) if "ICTV" in tags else statuses.get(name, "NA")
            attrs["ictv"] = {"value": value}
            if key in genotypes:
                attrs["genotype"] = {"value": genotypes[key]}
        enrich_tree(record, samples=samples, history=history, hosts=hosts)
