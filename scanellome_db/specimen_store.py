"""Backfill versioned specimen metadata and citations without storing GenBank sequences."""

import argparse
import csv
from datetime import date, datetime, timezone
import json
import os
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

from .backfill_samples import BATCH, read_table
from .config import locked
from .core import atomic_bytes
from .ncbi import NCBI
from .specimen import _LINKS, parse_specimen
from .specimen_biosample import enrich_biosamples, needs_biosample

TABLE = Path("config/specimen_metadata.jsonl")
_VERSION = re.compile(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*")
_LISTS = {"isolation_source", "tissue_type", "biosample", "bioproject"}
_BIO = {"biosample_source", "biosample_tissue"}
_FIELDS = _LISTS | {"accession_version", "sample_type", "references"}
_REF = {"authors", "kind", "title", "journal", "consortium", "submission_date", "pubmed", "doi"}


def _version(key):
    if not isinstance(key, str) or len(key) > 64 or not _VERSION.fullmatch(key):
        raise ValueError("Expected a versioned GenBank accession")
    return key


def _strings(values):
    return isinstance(values, list) and all(isinstance(v, str) for v in values)


def _valid(row):
    if not isinstance(row, dict) or row.keys() - {"fetched_on"} not in (_FIELDS, _FIELDS | _BIO):
        return False
    if "biosample_source" in row and (not all(_strings(row[k]) for k in _BIO | {"biosample"})
                                      or len(row["biosample"]) != 1
                                      or not re.fullmatch(_LINKS["biosample"], row["biosample"][0])):
        return False
    fetched = row.get("fetched_on", "")
    if "fetched_on" in row and (not isinstance(fetched, str) or date.fromisoformat(fetched).isoformat() != fetched):
        return False
    return (isinstance(row["sample_type"], str) and all(_strings(row[k]) for k in _LISTS)
            and isinstance(row["references"], list)
            and all(isinstance(r, dict) and r.keys() == _REF and _strings(r["authors"])
                    and all(isinstance(r[k], str) for k in _REF - {"authors"})
                    and r["kind"] in ("submission", "publication", "patent", "unpublished")
                    and not (r["kind"] == "submission" and r["journal"]) for r in row["references"]))


def decode_specimens(data):
    rows = {}
    for line in (data or b"").splitlines():
        row = json.loads(line)
        if not _valid(row) or _version(row["accession_version"]) in rows:
            raise ValueError("Invalid or duplicate specimen metadata")
        rows[row["accession_version"]] = row
    return rows


def read_specimens(root):
    path = Path(root) / TABLE
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Unexpected specimen table link")
    return decode_specimens(path.read_bytes()) if path.exists() else {}


def inventory(root):
    root = Path(root).resolve()
    keys = {r["accession_version"] for r in read_table(root).values()}
    sources = root / "config/unclassified_sources.tsv"
    if sources.is_symlink() or (root / "candidates").is_symlink():
        raise ValueError("Unexpected sample input link")
    if sources.exists():
        with sources.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                keys.add(_version(row.get("accession_version")))
    for path in root.glob("candidates/*/samples.json"):
        if path.is_symlink() or path.parent.is_symlink():
            raise ValueError("Unexpected sample input link")
        samples = json.loads(path.read_bytes())
        if not isinstance(samples, dict):
            raise ValueError("Invalid candidate sample inventory")
        keys.update(_version(k) for k in samples if "." in k)
    return keys


def _fetch(client, batch):
    try:
        raw = client.request("efetch.fcgi", db="nuccore", id=",".join(batch), rettype="gb", retmode="xml")
    except RuntimeError as exc:
        # An invalid identifier can cause EFetch to reject its entire batch.
        if not str(exc).endswith(("HTTP 400", "HTTP 404")):
            raise
        if len(batch) == 1:
            return {}
        mid = len(batch) // 2
        return _fetch(client, batch[:mid]) | _fetch(client, batch[mid:])
    root = ElementTree.fromstring(raw)
    if root.tag != "GBSet" or any(record.tag != "GBSeq" for record in root):
        raise ValueError("Unexpected GenBank response")
    rows, seen = {}, set()
    for record in root:
        key = record.findtext("GBSeq_accession-version")
        primary = record.findtext("GBSeq_primary-accession")
        if key not in batch or key in seen or primary not in (None, key.partition(".")[0]):
            raise ValueError("Unexpected or duplicate GenBank accession")
        seen.add(key)
        if any(f.text == "source" for f in record.findall(".//GBFeature_key")):
            rows[key] = parse_specimen(record)
    return rows


def _line(row):
    return (json.dumps(row, ensure_ascii=False, sort_keys=True, separators=(",", ":")) + "\n").encode()


def backfill(root, client=None, *, accessions=None, refresh=False, limit=None, biosample=False):
    root = Path(root)
    keys = inventory(root) if accessions is None else {_version(k) for k in accessions}
    if not keys or (limit is not None and limit < 1):
        raise ValueError("Expected versioned accessions and a positive limit")
    saved = read_specimens(root)
    todo = sorted(keys - saved.keys())
    print(f"{len(keys)} requested, {len(todo)} missing", flush=True)
    today = datetime.now(timezone.utc).date().isoformat()
    if refresh:
        existing = keys & saved.keys()
        if limit is not None and accessions is None:
            # A bounded run can resume on the same day even if dates tie.
            existing = {k for k in existing if saved[k].get("fetched_on") != today or
                        (biosample and needs_biosample(saved[k]) and "biosample_source" not in saved[k])}
        todo.extend(sorted(existing, key=lambda k: (saved[k].get("fetched_on", ""), k)))
    if client is None or not todo:
        return 0
    path = root / TABLE
    path.parent.mkdir(exist_ok=True)
    with locked(path.parent):
        if read_specimens(root) != saved:
            raise RuntimeError("Specimen table changed. Retry the update.")
        lines = {k: _line(row) for k, row in saved.items()}
        biosample_cache, missed = {}, set()
        start = count = 0
        dirty = False
        try:
            while start < len(todo) and (limit is None or count < limit):
                size = BATCH if limit is None else min(BATCH, limit - count)
                batch = todo[start:start + size]
                rows = _fetch(client, batch)
                missed.update(enrich_biosamples(rows, saved, client if biosample else None, biosample_cache))
                for key in sorted(set(batch) - rows.keys()):
                    print("No verified source record, retry " + key, file=sys.stderr)
                for key, row in rows.items():
                    lines[key] = _line(dict(row, fetched_on=today))
                count += len(rows)
                start += len(batch)
                dirty |= bool(rows)
                print(f"Checked {start}/{len(todo)}, retrieved {count}", flush=True)
                if dirty and start % (10 * BATCH) == 0:
                    atomic_bytes(path, b"".join(lines[k] for k in sorted(lines)))
                    dirty = False
        finally:
            if dirty:
                atomic_bytes(path, b"".join(lines[k] for k in sorted(lines)))
    if missed:
        print(f"{len(missed)} BioSample links not verified. Retry with --refresh --biosample.", file=sys.stderr)
    return 3 if count < start or missed else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--check", action="store_true", help="Check local counts without fetching or writing")
    parser.add_argument("--accession", action="append", help="Explicit accession.version (repeatable)")
    parser.add_argument("--limit", type=int, help="Maximum number of successfully fetched records")
    parser.add_argument("--biosample", action="store_true",
                        help="Check exact BioSample links for missing fields. Add --refresh for existing records.")
    parser.add_argument("--refresh", action="store_true",
                        help="Refresh oldest records first. Limited inventory runs skip records checked today.")
    parser.add_argument("--email", default=os.getenv("NCBI_EMAIL", ""))
    args = parser.parse_args()
    if not args.check and not re.fullmatch(r"[^@\s]+@[^@\s]+", args.email):
        parser.error("Set NCBI_EMAIL or provide --email")
    try:
        return backfill(args.root, None if args.check else NCBI(args.email), accessions=args.accession,
                        refresh=args.refresh, limit=args.limit, biosample=args.biosample)
    except (OSError, RuntimeError, ValueError, csv.Error, ElementTree.ParseError) as exc:
        parser.exit(1, f"{exc}\nCheck the specimen table and rerun to resume.\n")


if __name__ == "__main__":
    sys.exit(main())
