"""Preserve public sample descriptors separately from curated host labels."""

import json
from pathlib import Path
import re

FIELDS = {"source_host": 256, "collection_date": 96, "country": 128, "isolate": 256}
LEGACY_FIELDS = FIELDS.keys() - {"isolate"}
ACCESSION = re.compile(r"[A-Z][A-Z0-9_]*[0-9](?:\.[0-9]+)?")
MISSING = {
    "", "-", "?", "na", "n/a", "none", "null", "missing", "unknown",
    "not applicable", "not collected", "not available", "not provided", "not reported",
    "not specified", "undetermined", "unavailable", "unspecified", "restricted access",
    "withheld", "redacted", "masked", "confidential",
}


def _value(field, text):
    if not isinstance(text, str) or not text.isprintable() or "<" in text or ">" in text:
        return "NA"
    if field == "country":
        text = text.partition(":")[0]
    text = text.strip()
    if len(text) > FIELDS[field] or text.partition(":")[0].strip().casefold() in MISSING:
        return "NA"
    return text


def parse_sample(record):
    values = {"host": [], "collection_date": [], "geo_loc_name": [], "country": [], "isolate": []}
    for feature in record.findall(".//GBFeature"):
        if feature.findtext("GBFeature_key") != "source":
            continue
        for qualifier in feature.findall(".//GBQualifier"):
            key = qualifier.findtext("GBQualifier_name")
            if key in values:
                values[key].append(qualifier.findtext("GBQualifier_value", ""))

    def unique(field, entries):
        variants = {_value(field, text) for text in entries}
        return variants.pop() if len(variants) == 1 else "NA"

    return {
        "source_host": unique("source_host", values["host"]),
        "collection_date": unique("collection_date", values["collection_date"]),
        "country": unique("country", values["geo_loc_name"] or values["country"]),
        "isolate": unique("isolate", values["isolate"]),
    }


def validate_samples(mapping):
    if not isinstance(mapping, dict):
        raise ValueError("Expected sample metadata by accession")
    for key, row in mapping.items():
        if not isinstance(key, str) or len(key) > 64 or not ACCESSION.fullmatch(key):
            raise ValueError("Invalid sample accession")
        if not isinstance(row, dict) or row.keys() not in (LEGACY_FIELDS, FIELDS.keys()):
            raise ValueError("Invalid sample metadata fields for " + key)
        if any(not isinstance(v, str) or _value(k, v) != v for k, v in row.items()):
            raise ValueError("Invalid sample metadata value for " + key)
    return mapping


def read_samples(snapshot, genus=None):
    if snapshot is None:
        return {}
    path = Path(snapshot) / "snapshot.json"
    if path.is_symlink():
        raise ValueError("Unexpected sample metadata link")
    if not path.exists():
        return {}
    raw = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(raw, dict) or not isinstance(raw.get("files", {}), dict):
        raise ValueError("Invalid sample metadata manifest")
    samples = {}
    for name, entry in raw.get("files", {}).items():
        if genus is not None and name != genus:
            continue
        if not isinstance(entry, dict):
            raise ValueError("Invalid sample metadata entry")
        for key, row in validate_samples(entry.get("samples", {})).items():
            if samples.setdefault(key, row) != row:
                raise ValueError("Conflicting sample metadata for " + key)
    return samples
