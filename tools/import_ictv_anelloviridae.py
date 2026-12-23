"""Regenerate the family catalogue offline using the pinned ICTV VMR workbook.

Requires openpyxl only for this standalone import. From the repository root run
python tools/import_ictv_anelloviridae.py VMR_MSL41.v1.20260729.xlsx [--check]
"""

import argparse
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from pathlib import Path
import re

VERSION = "VMR_MSL41.v1.20260729"
SHEET = "VMR MSL41"
SOURCE = "https://ictv.global/sites/default/files/VMR/" + VERSION + ".xlsx"
SOURCE_SHA256 = "b79b5d82a1b3b8e9dd5e19afe8fe1a8f441267474918a7cefa8ae4913adf45bb"
FAMILY = "Anelloviridae"
COLUMNS = ("Family", "Exemplar or additional isolate", "Genus", "Species", "Virus GENBANK accession")
OUTPUT = "ictv_anelloviridae.tsv"
PROVENANCE = "ictv_anelloviridae.json"


def extract(rows):
    """Project only ICTV exemplar metadata. Reject ambiguous records."""
    rows = iter(rows)
    headers = tuple(next(rows, ()))
    if any(headers.count(name) != 1 for name in COLUMNS):
        raise ValueError("Missing or ambiguous VMR columns")
    positions = [headers.index(name) for name in COLUMNS]
    result, species_seen, roots = [], set(), set()
    for number, row in enumerate(rows, start=2):
        if len(row) <= max(positions):
            raise ValueError(f"Incomplete VMR row {number}")
        family, kind, genus, species, identifier = (row[i] for i in positions)
        if family != FAMILY or kind != "E":
            continue
        if not (isinstance(genus, str) and re.fullmatch(r"[A-Z][A-Za-z]+virus", genus)
                and isinstance(species, str) and re.fullmatch(genus + r" [a-z0-9]+", species)):
            raise ValueError(f"Unexpected taxon at VMR row {number}")
        match = re.fullmatch(r"([A-Z]+[0-9]+)(?:\.[1-9][0-9]*)?", str(identifier))
        if not match:
            raise ValueError(f"Expected one GenBank accession at VMR row {number}")
        root = match[1]
        if species in species_seen or root in roots:
            raise ValueError(f"Duplicate species or accession at VMR row {number}")
        species_seen.add(species)
        roots.add(root)
        result.append((genus, species, root, VERSION))
    if not result:
        raise ValueError("No Anelloviridae exemplars in the workbook")
    return sorted(result)


def render(rows):
    stream = StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(("genus", "species", "accession", "version"))
    writer.writerows(rows)
    data = stream.getvalue().encode("utf-8")
    metadata = dict(
        title="ICTV Virus Metadata Resource (VMR)",
        producer="International Committee on Taxonomy of Viruses (ICTV)",
        contributors=["Elliot Lefkowitz", "Donald B. Smith", "Robert Hendrickson"],
        version=VERSION, release_date="2026-07-29", worksheet=SHEET,
        publication="https://ictv.global/vmr", source=SOURCE, source_sha256=SOURCE_SHA256,
        archive="https://zenodo.org/records/21694279",
        license="https://creativecommons.org/licenses/by/4.0/",
        family=FAMILY, selection="Exemplar or additional isolate = E",
        transformation="Retain genus, species and GenBank accession root. Add VMR version and sort.",
        genera=len({row[0] for row in rows}), exemplars=len(rows),
        file=OUTPUT, sha256=sha256(data).hexdigest(),
    )
    return {OUTPUT: data, PROVENANCE: (json.dumps(metadata, indent=2, sort_keys=True) + "\n").encode()}


def generate(path):
    source = path.read_bytes()
    if sha256(source).hexdigest() != SOURCE_SHA256:
        raise ValueError("Expected the official " + VERSION + ".xlsx from " + SOURCE)
    try:
        from openpyxl import load_workbook
    except ImportError as exc:
        raise ValueError("Install openpyxl for this offline import") from exc
    workbook = load_workbook(BytesIO(source), read_only=True, data_only=True)
    try:
        rows = extract(workbook[SHEET].values)
    finally:
        workbook.close()
    if len(rows) != 243 or len({row[0] for row in rows}) != 37:
        raise ValueError("Incomplete ICTV VMR family catalogue")
    return render(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("--check", action="store_true", help="Compare the generated files without writing")
    args = parser.parse_args(argv)
    folder = Path(__file__).resolve().parents[1] / "scanellome_db"
    try:
        output = generate(args.workbook)
        if folder.is_symlink() or any((folder / name).is_symlink() for name in output):
            raise ValueError("Refusing a symlinked catalogue destination")
        for name, data in output.items():
            path = folder / name
            if args.check:
                if path.read_bytes() != data:
                    raise ValueError("Catalogue mismatch in " + name)
            else:
                path.write_bytes(data)
        print(f"{VERSION} - 243 Anelloviridae exemplars in 37 genera")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
