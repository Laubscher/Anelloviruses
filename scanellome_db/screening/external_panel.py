"""Build and verify external ICTV references, isolated from candidate FASTAs."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from .discovery import _genus, _host
from ..align import coding_translation
from ..core import accession, records
from ..genbank_orf1 import _partial
from ..mirror_catalog import CATALOGUE, VERSION, VMR_HASH, exemplars
from ..ncbi import NCBI

PANEL = Path("config/external_orf1")
_COLUMNS = ("accession_version", "genus", "species", "source_host", "feature",
            "location", "status", "reason", "nt", "sequence_sha256")


def _feature(genus):
    # Some gyrovirus submissions number their small proteins ORF1.
    return "VP1" if genus == "Gyrovirus" else "ORF1"


def _translation(seq):
    if seq[:3] not in {"ATG", "TTG", "CTG"}:
        raise ValueError("invalid_start")
    protein, _, possible_stop = coding_translation(seq)
    if possible_stop or "X" in protein:
        raise ValueError("ambiguous_translation")
    # GenBank renders alternative initiation codons as methionine in table 1.
    return "M" + protein[1:]


def _annotated(feature, target):
    if feature.findtext("GBFeature_key") != "CDS":
        return False
    labels = set()
    for q in feature.findall(".//GBQualifier"):
        name = q.findtext("GBQualifier_name")
        value = q.findtext("GBQualifier_value", "")
        if name == "note":
            # Accept a standalone qualifier such as "unnamed protein product; ORF1".
            value = " ".join(part for part in value.split(";")
                             if re.fullmatch(r"\s*(?:ORF|VP)[ _-]*\d+[a-z]*\s*", part, re.I))
        elif name not in {"gene", "product"}:
            continue
        if re.search(r"\d\s*/\s*\d", value):
            return False
        for prefix, number in re.findall(
                r"\b(ORF|open[ _-]+reading[ _-]+frame|VP)[ _-]*(\d+[a-z]*)\b", value, re.I):
            labels.add(("VP" if prefix.upper() == "VP" else "ORF") + number)
    return labels == {target}


def _interval(locus):
    match = re.fullmatch(r"(complement\()?([1-9]\d*)\.\.([1-9]\d*)(?(1)\))", locus)
    if not match:
        raise ValueError("unsupported_location")
    return int(match[2]) - 1, int(match[3]), bool(match[1])


def extract_cds(record, genus):
    """Return the submitted CDS, location and rejection reason. Never infer a missing CDS."""
    matches = [f for f in record.findall(".//GBFeature") if _annotated(f, _feature(genus))]
    if not matches:
        return "", "", "no_explicit_cds"
    if len(matches) != 1:
        return "", "", "multiple_cds"
    feature, = matches
    locus = feature.findtext("GBFeature_location", "").strip()
    if any(_partial(feature, locus)) or re.search(r"[<>]", locus):
        return "", "", "partial_cds"
    qualifiers = defaultdict(list)
    for q in feature.findall(".//GBQualifier"):
        qualifiers[q.findtext("GBQualifier_name")].append(q.findtext("GBQualifier_value", ""))
    if (set(qualifiers) & {"pseudo", "pseudogene", "exception", "transl_except", "ribosomal_slippage"}
            or qualifiers.get("codon_start", ["1"]) != ["1"]
            or qualifiers.get("transl_table", ["1"]) != ["1"]):
        return "", "", "unsupported_cds"
    genome = record.findtext("GBSeq_sequence", "").upper()
    try:
        start, end, reverse = _interval(locus)
    except ValueError:
        return "", "", "unsupported_location"
    if end > len(genome) or start >= end:
        return "", "", "out_of_bounds"
    seq = genome[start:end]
    if reverse:
        seq = seq.translate(str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN"))[::-1]
    try:
        protein = _translation(seq)
    except ValueError as exc:
        return "", "", "ambiguous_translation" if str(exc) == "ambiguous_translation" else "invalid_cds"
    if qualifiers.get("translation") != [protein]:
        return "", "", "unverified_translation"
    return seq, locus, ""


def _catalogue():
    return {key: value for key, value in exemplars().items() if value[0] not in CATALOGUE}


def _fetch(client, identifiers):
    for pos in range(0, len(identifiers), 48):
        batch = identifiers[pos:pos+48]
        xml = client.request("efetch.fcgi", db="nuccore", id=",".join(batch), rettype="gb", retmode="xml")
        root = ElementTree.fromstring(xml)
        if root.tag != "GBSet" or any(record.tag != "GBSeq" for record in root):
            raise ValueError("Unexpected GenBank response")
        found = {record.findtext("GBSeq_primary-accession"): record for record in root}
        if len(found) != len(root) or found.keys() != set(batch):
            raise ValueError("Missing, repeated or superseded GenBank accession")
        for key in batch:
            yield key, found[key]


def _header(version, genus, species):
    return f"{version},GENUS={genus},SPECIES={species.replace(' ', '_')},FEATURE={_feature(genus)},SOURCE=GenBank"


def _hash(raw):
    return sha256(raw).hexdigest()


def _checksums(files):
    return dict(schema="scanellome-external-orf1-v1", vmr=VERSION, vmr_sha256=VMR_HASH,
                files={name: _hash(raw) for name, raw in files.items()})


def build(client, output):
    """Stage a new reference panel. Incomplete responses never overwrite a prior snapshot."""
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError("Choose a new directory to review before replacing " + str(output))
    panel = _catalogue()
    table = StringIO()
    writer = csv.writer(table, delimiter="\t", lineterminator="\n")
    writer.writerow(_COLUMNS)
    fasta = defaultdict(list)
    for key, record in _fetch(client, sorted(panel)):
        genus, species = panel[key]
        version = record.findtext("GBSeq_accession-version", "")
        if not re.fullmatch(re.escape(key) + r"\.[1-9]\d*", version):
            raise ValueError("Unexpected GenBank version for " + key)
        genome = record.findtext("GBSeq_sequence", "")
        if not genome or str(len(genome)) != record.findtext("GBSeq_length"):
            raise ValueError("Incomplete GenBank record for " + key)
        lineage = record.findtext("GBSeq_taxonomy", "").strip().rstrip(".").split(";")
        if ("Anelloviridae" not in {name.strip() for name in lineage}
                or record.findtext("GBSeq_division") not in {"VRL", "ENV"}
                or _genus(record) not in {"", genus}):
            seq, locus, reason = "", "", "taxonomy_or_division_conflict"
        else:
            seq, locus, reason = extract_cds(record, genus)
        if seq:
            fasta[genus].append(f">{_header(version, genus, species)}\n{seq}\n")
        writer.writerow([version, genus, species, _host(record), _feature(genus), locus,
                         "excluded" if reason else "included", reason, len(seq), _hash(seq.encode()) if seq else "-"])
    files = {name + ".fasta": "".join(rows).encode("ascii") for name, rows in fasta.items()}
    files["manifest.tsv"] = table.getvalue().encode("utf-8")
    files["checksums.json"] = (json.dumps(_checksums(files), sort_keys=True, indent=2) + "\n").encode()
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temporary:
        folder = Path(temporary) / "panel"
        folder.mkdir()
        for name, data in files.items():
            (folder / name).write_bytes(data)
        panel = _load(folder)
        folder.rename(output)
    return panel


def _load(folder):
    panel = _catalogue()
    genera = {g for g, _ in panel.values()}
    expected = {g + ".fasta" for g in genera} | {"manifest.tsv", "checksums.json"}
    if (folder.resolve() != folder.absolute() or not folder.is_dir()
            or {p.name for p in folder.iterdir()} != expected
            or any(p.is_symlink() or not p.is_file() for p in folder.iterdir())):
        raise ValueError("Incomplete or unsafe external reference panel")
    files = {name: (folder / name).read_bytes() for name in expected}
    if json.loads(files.pop("checksums.json")) != _checksums(files):
        raise ValueError("External panel checksum or ICTV snapshot mismatch")
    manifest = csv.reader(StringIO(files.pop("manifest.tsv").decode()), delimiter="\t", strict=True)
    if tuple(next(manifest, [])) != _COLUMNS:
        raise ValueError("Unexpected external reference columns")
    included, result = {}, {}
    for row in manifest:
        version, genus, species, _, feature, locus, status, reason, length, checksum = row
        key = accession(version)
        if (not re.fullmatch(re.escape(key) + r"\.[1-9]\d*", version) or
                panel.pop(key, None) != (genus, species) or feature != _feature(genus)):
            raise ValueError("Unknown or repeated external reference")
        if status == "excluded" and reason and length == "0" and not locus and checksum == "-":
            continue
        start, end, _ = _interval(locus)
        if status != "included" or reason or not 0 < end - start == int(length):
            raise ValueError("Invalid external reference metadata")
        included[key] = (genus, _header(version, genus, species), int(length), checksum)
    for genus in sorted(genera):
        rows = records(files[genus + ".fasta"].decode("ascii"))
        if not rows:
            raise ValueError("Empty external reference file for " + genus)
        for header, seq in rows:
            key = accession(header)
            if included.pop(key, None) != (genus, header, len(seq), _hash(seq.encode())):
                raise ValueError("Incorrect or repeated external CDS")
            _translation(seq)
            result[key] = (genus, seq)
    if panel or included:
        raise ValueError("Missing external ICTV references")
    return result


def load_panel(root):
    """Return only validated references keyed by the unversioned ICTV accession."""
    folder = Path(root).resolve() / PANEL
    if not folder.exists() and not folder.is_symlink():
        return {}
    return _load(folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New directory for review before installation")
    parser.add_argument("--email", required=True, help="NCBI contact")
    args = parser.parse_args()
    rows = build(NCBI(args.email), args.out)
    print(f"{len(rows)} external references in {len({g for g, _ in rows.values()})} genera")


if __name__ == "__main__":
    main()
