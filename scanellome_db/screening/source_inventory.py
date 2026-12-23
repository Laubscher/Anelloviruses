"""Remove runner-local GenBank inputs after extraction, before checkpoint upload."""

import json
import re

from ..candidate_state import json_bytes, sha
from ..core import atomic_bytes, digest, read_fasta
from ..sample_metadata import ACCESSION

MANIFEST = "download_inventory.json"


def compact(folder):
    """The checkpoint signs the inventory together with screened ORF1s."""
    raw = json.loads((folder / "snapshot.json").read_bytes())
    if raw.get("source") != "ncbi" or raw.get("orf1") or raw.get("schema") != "scanellome-input-v2":
        return
    result = {}
    for genus, item in raw["files"].items():
        for suffix, key in ((".fasta", "sha256"), (".quarantine.fasta", "quarantine_sha256")):
            if key not in item:
                continue
            source = folder / (genus + suffix)
            if source.is_symlink() or source.parent != folder or digest(source) != item[key]:
                raise ValueError("Download changed after screening")
            rows = {name: [sha(seq.encode("ascii")), len(seq)] for name, seq in read_fasta(source)}
            result[source.name] = dict(source_sha256=item[key], records=rows)
    atomic_bytes(folder / MANIFEST, json_bytes(result))
    for name in result:
        (folder / name).unlink()


def load(folder, raw):
    path = folder / MANIFEST
    if path.is_symlink() or raw.get("source") != "ncbi" or raw.get("orf1"):
        raise ValueError("Invalid download inventory")
    data = json.loads(path.read_bytes())
    result = {}
    for genus, item in raw["files"].items():
        for suffix, key in ((".fasta", "sha256"), (".quarantine.fasta", "quarantine_sha256")):
            if key not in item:
                continue
            name = genus + suffix
            details = data.pop(name, {})
            if ((folder / name).exists() or details.get("source_sha256") != item[key]
                    or not isinstance(details.get("records"), dict)):
                raise ValueError("Invalid download inventory file list")
            rows = details["records"]
            for header, (checksum, length) in rows.items():
                if (not ACCESSION.fullmatch(header) or not re.fullmatch("[0-9a-f]{64}", checksum)
                        or type(length) is not int or length < 1):
                    raise ValueError("Invalid download inventory record")
            result[name] = rows
    if data:
        raise ValueError("Unexpected download inventory file")
    return result
