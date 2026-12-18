"""Fill the historical sample table once, resuming from completed accessions."""

import argparse
import csv
import io
import os
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

from .config import locked
from .core import accession, atomic_bytes
from .ncbi import NCBI
from .sample_metadata import parse_sample, validate_samples


TABLE = Path("config/sample_metadata.tsv")
COLUMNS = ("accession", "accession_version", "collection_date", "country", "isolate")
KEY = re.compile(r"[A-Z]{1,6}_?[0-9]{5,12}")
BATCH = 60


def read_table(root):
    path = Path(root) / TABLE
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Unexpected metadata table link")
    if not path.exists():
        return {}
    samples = {}
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames not in (list(COLUMNS[:-1]), list(COLUMNS)):
            raise ValueError("Invalid sample metadata columns")
        for row in rows:
            key = row.pop("accession")
            version = row.get("accession_version")
            if (not key or not KEY.fullmatch(key) or key in samples or not version
                    or not re.fullmatch(key + r"\.[1-9][0-9]*", version) or None in row):
                raise ValueError(f"Invalid or duplicate sample on line {rows.line_num}")
            # A blank isolate is pending. NA means GenBank was checked.
            if row.get("isolate") == "":
                del row["isolate"]
            fields = {name: value for name, value in row.items() if name != "accession_version"}
            validate_samples({version: dict(source_host="NA", **fields)})
            samples[key] = row
    return samples


def _save(root, samples):
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for key in sorted(samples):
        writer.writerow(dict(accession=key, **samples[key]))
    atomic_bytes(root / TABLE, buf.getvalue().encode("utf-8"))


def _sources(root):
    yield from root.glob("src/db_*/*/*.fasta")
    for name in ("all_sequences.fasta", "representatives.fasta"):
        yield from root.glob("candidates/*/" + name)
    latest = {}
    for path in root.glob("FASTA/*.fasta"):
        match = re.fullmatch(r"([A-Za-z]+)_(20[0-9]{2})\.([1-9][0-9]*)", path.stem)
        if match:
            version = (int(match[2]), int(match[3]))
            if match[1] not in latest or version > latest[match[1]][0]:
                latest[match[1]] = version, path
    for _, path in latest.values():
        yield path


def inventory(root):
    versions, issues = {}, set()
    for path in _sources(root):
        with path.open(encoding="utf-8-sig") as stream:
            for number, line in enumerate(stream, 1):
                if not line.startswith(">"):
                    continue
                try:
                    key = accession(line).upper()
                    if not KEY.fullmatch(key):
                        raise ValueError()
                except ValueError:
                    issues.add(f"Invalid accession at {path}:{number}")
                    continue
                token = line.split()[0].split(",")[0].upper()
                match = re.search(key + r"(\.[1-9][0-9]*)(?:\||$)", token)
                known = versions.setdefault(key, set())
                if match:
                    known.add(key + match[1])
    ids = {}
    for key, values in versions.items():
        if len(values) > 1:
            issues.add("Conflicting accession versions - " + ", ".join(sorted(values)))
        else:
            ids[key] = next(iter(values), key)
    return ids, issues


def _batch(client, keys, ids):
    xml = client.request("efetch.fcgi", db="nuccore", id=",".join(ids[key] for key in keys),
                         rettype="gb", retmode="xml")
    data = ElementTree.fromstring(xml)
    if data.tag != "GBSet" or any(record.tag != "GBSeq" for record in data):
        raise ValueError("Unexpected GenBank response")
    result = {}
    for record in data:
        version = record.findtext("GBSeq_accession-version", "")
        key = version.partition(".")[0]
        if (key not in keys or key in result or not re.fullmatch(key + r"\.[1-9][0-9]*", version)
                or record.findtext("GBSeq_primary-accession", key) != key or ids[key] not in (key, version)):
            raise ValueError("Unexpected or duplicate GenBank accession - " + version[:32])
        if not any(f.findtext("GBFeature_key") == "source" for f in record.findall(".//GBFeature")):
            continue
        fields = parse_sample(record)
        result[key] = dict(accession_version=version, collection_date=fields["collection_date"],
                           country=fields["country"], isolate=fields["isolate"])
    return result


def backfill(root, client=None):
    root = Path(root)
    ids, issues = inventory(root)
    saved = read_table(root)
    if not ids:
        raise ValueError("No accessions found. Run from the repository root.")
    requests = {key: version for key, version in ids.items() if key not in saved}
    for key, row in saved.items():
        if ids.get(key, key) not in (key, row["accession_version"]):
            issues.add("Existing version kept for " + key + " - local version differs")
        elif "isolate" not in row:
            requests[key] = row["accession_version"]
    todo = sorted(requests)
    total = len(ids.keys() | saved.keys())
    print(f"{total} accessions, {total - len(todo)} recorded, {len(todo)} pending", flush=True)
    if client is not None and todo:
        folder = (root / TABLE).parent
        folder.mkdir(exist_ok=True)
        with locked(folder):
            if read_table(root) != saved:
                raise RuntimeError("Sample table changed. Run again.")
            for start in range(0, len(todo), BATCH):
                batch = todo[start:start + BATCH]
                rows = _batch(client, batch, requests)
                if rows:
                    for key, row in rows.items():
                        if key in saved:
                            saved[key]["isolate"] = row["isolate"]
                        else:
                            saved[key] = row
                    _save(root, saved)
                for key in set(batch) - rows.keys():
                    issues.add("No verified source record. Retry " + requests[key])
                print(f"Checked {start + len(batch)}/{len(todo)} - {len(rows)}/{len(batch)} saved", flush=True)
    for error in sorted(issues):
        print(error, file=sys.stderr)
    return 1 if issues else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="List local counts without writing or contacting GenBank")
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL", ""), help="NCBI contact email (or NCBI_EMAIL)")
    args = parser.parse_args()
    if not args.check and not re.fullmatch(r"[^@\s]+@[^@\s]+", args.email):
        parser.error("Set NCBI_EMAIL or provide --email")
    try:
        return backfill(Path.cwd(), None if args.check else NCBI(args.email))
    except (OSError, RuntimeError, ValueError, ElementTree.ParseError, csv.Error) as exc:
        parser.exit(1, f"{exc}\nCompleted batches are preserved. Resolve the error and rerun.\n")


if __name__ == "__main__":
    sys.exit(main())
