"""FASTA parsing, ICTV rules and legacy ORF extraction."""

import csv
import hashlib
from pathlib import Path
import re
import tempfile

from .codons import IUPAC, amino_options

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
DNA = set(IUPAC)
GROUP_MIN = 64
SPECIES_BOUNDARY = 69


class InvalidORF1(ValueError):
    """Validation error affecting a single ORF1 record."""


def accession(header):
    if not header.lstrip(">").strip():
        raise ValueError("Empty FASTA header")
    token = header.lstrip(">").split()[0].split(",")[0]
    if "|" in token:
        parts = token.split("|")
        for i, part in enumerate(parts[:-1]):
            if part in {"gb", "ref", "emb", "dbj", "tpg", "tpe", "tpd"}:
                token = parts[i + 1]
                break
    legacy = re.fullmatch(
        r"(?:TTV|TTMV|TTMDV)\d+[-_]([A-Z]{1,4}_?\d{5,}(?:\.\d+)?)", token, re.I
    )
    if legacy:
        token = legacy[1].upper()
    token = re.sub(r"\.\d+$", "", token)
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", token):
        raise ValueError("Invalid FASTA ID - " + token)
    return token


def records(text):
    result, header, seq = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                result.append((header, "".join(seq).upper()))
            header, seq = line[1:], []
        elif header is None:
            raise ValueError("Data before first FASTA header")
        else:
            seq.append("".join(line.split()))
    if header is not None:
        result.append((header, "".join(seq).upper()))
    for header, sequence in result:
        if not sequence:
            raise ValueError("Empty record - " + header)
        invalid = set(sequence) - DNA
        if invalid:
            raise ValueError(
                "Invalid alphabet for " + header + ": " + repr("".join(sorted(invalid)))
            )
    return result


def read_fasta(path):
    try:
        return records(Path(path).read_text())
    except ValueError as exc:
        raise ValueError(str(path) + ": " + str(exc)) from exc


def fasta_accessions(path):
    ids = []
    with Path(path).open() as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if line.startswith(">"):
                try:
                    ids.append(accession(line[1:]))
                except ValueError as exc:
                    raise ValueError(
                        str(path) + ": line " + str(line_number) + ": " + str(exc)
                    ) from exc
            elif line and not ids:
                raise ValueError(str(path) + ": data before first FASTA header")
    if not ids:
        raise ValueError(str(path) + ": missing FASTA header")
    return ids


def write_fasta(path, rows):
    with Path(path).open("w") as handle:
        for header, sequence in rows:
            handle.write(">" + header + "\n" + sequence + "\n")


def write_tsv(path, fields, rows):
    with Path(path).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_ictv(src):
    path = src / "lookUpTable" / "ICTV.csv"
    if not path.is_file():
        raise ValueError("Missing ICTV table - " + str(path))
    statuses = {}
    with path.open(newline="") as handle:
        for number, row in enumerate(csv.reader(handle), 1):
            if (
                not row
                or not any(value.strip() for value in row)
                or row[0].lstrip().startswith("#")
            ):
                continue
            if len(row) != 2 or row[1].strip().lower() not in {"true", "false"}:
                raise ValueError("Invalid ICTV record - %s:%d" % (path, number))
            species, official = row[0].strip(), row[1].strip().lower() == "true"
            if not species or (species in statuses and statuses[species] != official):
                raise ValueError("Missing or conflicting ICTV status - " + species)
            statuses[species] = official
    return statuses


def ictv_status(species, statuses):
    if "%" in species or "&" in species:
        return "composite"
    if species not in statuses:
        return "unknown"
    return "official" if statuses[species] else "candidate"


def classification_decision(hits, statuses):
    qualifying = {species: hit for species, hit in hits.items() if hit[0] > SPECIES_BOUNDARY}
    if not qualifying:
        return (
            None,
            "exactly_69" if any(h[0] == SPECIES_BOUNDARY for h in hits.values()) else "no_hit",
            [],
        )
    if len(qualifying) == 1:
        return next(iter(qualifying)), "single_species", []
    kinds = {species: ictv_status(species, statuses) for species in qualifying}
    if any(kind in {"unknown", "composite"} for kind in kinds.values()):
        return None, "ictv_status_review", []
    official = [s for s in qualifying if kinds[s] == "official"]
    candidates = [s for s in qualifying if kinds[s] == "candidate"]
    if not candidates:
        highest = max(hit[0] for hit in qualifying.values())
        best = [s for s, hit in qualifying.items() if hit[0] == highest]
        return (
            (best[0], "best_ictv_identity_review", [])
            if len(best) == 1
            else (None, "tied_ictv_identity", [])
        )
    if len(official) > 1:
        return None, "candidate_multiple_ictv", []
    if official:
        return official[0], "proposed_merge_into_ictv", sorted(candidates)
    target = min(qualifying, key=lambda s: (-qualifying[s][0], s))
    return (
        target,
        "proposed_candidate_merge",
        sorted(s for s in qualifying if s != target),
    )


def inventory(src):
    by_genus, elsewhere = {}, set()
    for directory in sorted(src.glob("db_*")):
        if not directory.is_dir() or directory.name.startswith("db_Group"):
            continue
        genus = directory.name[3:].split("-")[0]
        ids = by_genus.setdefault(genus, set())
        for fasta in sorted(directory.glob("*/*.fasta")):
            ids.update(fasta_accessions(fasta))
        elsewhere.update(ids)
    from .registry import history_path, parse, BLOCKED

    path = history_path(src)
    if path.name == "accessions.tsv":
        entries = parse(path.read_bytes())
        excluded = {k for k, e in entries.items() if e.status in BLOCKED}
        return by_genus, elsewhere, set(entries), excluded
    history = {
        accession(x.strip())
        for x in (src / "acc.csv").read_text().splitlines()
        if x.strip()
    }
    excluded = set()
    for path in (src / "AC_list").glob("*.txt"):
        excluded.update(
            accession(x.strip())
            for x in path.read_text().splitlines()
            if x.strip() and not x.startswith("#")
        )
    return by_genus, elsewhere, history, excluded


def partition(ids, here, anywhere, history, excluded):
    groups = {
        key: []
        for key in (
            "present_here",
            "present_elsewhere",
            "excluded",
            "history_only",
            "new",
        )
    }
    seen = set()
    for full_id in ids:
        key = accession(full_id)
        if key in seen:
            raise ValueError("Multiple input versions - " + key)
        seen.add(key)
        category = (
            "excluded"
            if key in excluded
            else "present_here"
            if key in here
            else "present_elsewhere"
            if key in anywhere
            else "history_only"
            if key in history
            else "new"
        )
        groups[category].append(full_id)
    return groups


def extract_orfs(rows, src, folder, threads=1, *, minimum_by_accession=None):
    from .orf import extract_orfs as extract_parallel

    return extract_parallel(
        rows, src, folder, threads=threads, minimum_by_accession=minimum_by_accession
    )


def check_orf_minimum(minimum):
    if type(minimum) is not int or minimum not in (1500, 1800):
        raise ValueError("ORF1 minimum must be 1500 or 1800 nt")


def validate_extraction(sequence, header, *, minimum=1800):
    """Check the complete ORF1 including the stop codon before quality screening."""
    check_orf_minimum(minimum)
    if (
        len(sequence) < minimum
        or len(sequence) % 3
        or not DNA.issuperset(sequence)
        or sequence[:3] not in {"ATG", "ACG"}
        or sequence[-3:] not in {"TAG", "TAA", "TGA"}
        or any(
            sequence[i : i + 3] in {"TAG", "TAA", "TGA"}
            for i in range(3, len(sequence) - 3, 3)
        )
    ):
        raise InvalidORF1("Invalid ORF1 - " + header)


def validate_orf1(sequence, header, *, minimum=1800):
    """Reject definite internal stops even on manual paths outside the quality screen."""
    validate_extraction(sequence, header, minimum=minimum)
    for i in range(3, len(sequence) - 3, 3):
        if amino_options(sequence[i:i + 3]) == {"*"}:
            raise InvalidORF1(f"Internal stop at codon {i // 3 + 1} - {header}")


import os


def fasta_snapshot(path):
    data = Path(path).read_bytes()
    try:
        rows = records(data.decode())
    except ValueError as exc:
        raise ValueError(str(path) + ": " + str(exc)) from exc
    return rows, hashlib.sha256(data).hexdigest()


def write_lines(path, lines):
    Path(path).write_text("".join(str(line) + "\n" for line in lines))


def atomic_bytes(path, data):
    fd, temporary = tempfile.mkstemp(prefix=".update2026-", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(temporary, (path.stat().st_mode & 0o777) if path.exists() else 0o644)
        os.replace(temporary, path)
        from .config import sync_directory

        sync_directory(path.parent)
    finally:
        Path(temporary).unlink(missing_ok=True)
