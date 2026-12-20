"""Manual reference warnings, separate from both candidate QC and species status."""

import csv
from dataclasses import dataclass
from hashlib import sha256
import io
from pathlib import Path
import re

from .classify import group_references
from .config import GENERA, GROUPS, reference_decisions_path
from .core import InvalidORF1, accession, read_fasta, validate_orf1, write_tsv
from .ictv_representatives import exemplar_rows
from .policy import CurationPolicy
from .registry import parse


COLUMNS = ("genus", "ictv_species", "accession", "source", "sequence_sha256",
           "reason", "decision", "justification")
# New QC codes, frame/boundary problems, stops, provenance and manual holds
# are never waivable through this file.
REVIEWABLE = frozenset({"ambiguity_over_0.5pct"})


def parse_decisions(data):
    rows = csv.DictReader(io.StringIO(data.decode("utf-8-sig")), delimiter="\t")
    if rows.fieldnames != list(COLUMNS):
        raise ValueError("Invalid reference decisions header")
    decisions = {}
    for row in rows:
        if (None in row or not all(v and v.strip() == v and not set(v) & set("\t\r\n")
                                  for v in row.values())):
            raise ValueError(f"Invalid reference decision at line {rows.line_num}")
        key, genus = row["accession"], row["genus"]
        source = Path(row["source"])
        if (key in decisions or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)
                or genus not in GENERA.values() or not row["ictv_species"].startswith(genus + " ")
                or source.is_absolute() or len(source.parts) != 3 or ".." in source.parts
                or str(source) != row["source"] or source.suffix != ".fasta"
                or not re.fullmatch(r"db_" + re.escape(genus) + r"(?:-[A-Za-z0-9_]+)?", source.parts[0])
                or not re.fullmatch(r"[a-f0-9]{64}", row["sequence_sha256"])
                or row["reason"] not in REVIEWABLE or row["decision"] not in {"accepted", "revoked"}):
            raise ValueError(f"Invalid or duplicate reference decision at line {rows.line_num}")
        decisions[key] = row
    return decisions


def accepted_references(repo):
    """Only accept an exact, integrated, usable reference with the reviewed warning."""
    root = Path(repo) if isinstance(repo, (str, Path)) else repo.root
    path = reference_decisions_path(root)
    if path is None:
        return {}
    rows = parse_decisions(path.read_bytes())
    registry = root / "src/accessions.tsv"
    if not registry.is_file() or registry.is_symlink():
        return {}
    entries = parse(registry.read_bytes())
    preferred = exemplar_rows(root)
    policy = CurationPolicy()
    accepted = {}
    for key, row in rows.items():
        entry = entries.get(key)
        exemplar = preferred.get(key)
        if (row["decision"] != "accepted" or entry is None or entry.status != "integrated"
                or not entry.in_database or not exemplar
                or any(exemplar[k] != row[k] for k in ("genus", "ictv_species"))):
            continue
        source = root / "src" / row["source"]
        if not source.is_file() or any(p.is_symlink() for p in (source, *source.parents[:3])):
            continue
        records = read_fasta(source)
        if len(records) != 1:
            continue
        header, seq = records[0]
        if accession(header) != key or sha256(seq.encode()).hexdigest() != row["sequence_sha256"]:
            continue
        try:
            validate_orf1(seq, key)
        except InvalidORF1:
            continue
        if policy.quality(seq) == [row["reason"]]:
            accepted[key] = row
    # Recheck old receipts too when a group-only copy changes or conflicts.
    if accepted:
        for genus in GROUPS:
            for database, _, key, seq, _ in group_references(root / "src", genus):
                row = accepted.get(key)
                if row and not matches_reference(row, database, seq):
                    del accepted[key]
    return accepted


def matches_reference(row, database, sequence):
    return (Path(row["source"]).parts[0] == database
            and sha256(sequence.encode()).hexdigest() == row["sequence_sha256"])


@dataclass
class ReferenceFlags:
    reasons: dict
    accepted: dict

    @property
    def blocking(self):
        return self.reasons.keys() - self.accepted.keys()

    def write(self, path):
        write_tsv(path, ["accession", "reasons", "blocking", "informative", "decision",
                         "justification", "sequence_sha256"], [
            (key, "+".join(sorted(reasons)),
             "" if key in self.accepted else "+".join(sorted(reasons)),
             row.get("reason", ""), row.get("decision", ""), row.get("justification", ""),
             row.get("sequence_sha256", ""))
            for key, reasons in sorted(self.reasons.items())
            for row in [self.accepted.get(key, {})]
        ])
