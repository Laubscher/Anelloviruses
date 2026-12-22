"""Shared curation filters for downloads, local queries and references."""

import csv
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path
from .align import coding_translation
from .codons import amino_options
from .core import InvalidORF1, accession

POLICY = "scanellome-curation-v1"


@dataclass(frozen=True)
class CurationPolicy:
    rules: dict = field(default_factory=dict)
    ambiguity_limit: Fraction = Fraction(1, 200)
    genus_queue: dict = field(default_factory=dict)
    retry_no_hit: dict = field(default_factory=dict)

    @classmethod
    def load(cls, path):
        rules = {}
        path = Path(path)
        if not path.is_file():
            raise ValueError("Missing curation table: " + str(path))
        if path.name == "accessions.tsv":
            from .registry import BLOCKED, parse
            from .genus_queue import destinations, retry_destinations

            entries = parse(path.read_bytes())
            return cls(
                {k: (e.status, e.reason) for k, e in entries.items() if e.status in BLOCKED},
                genus_queue=destinations(entries, path.parent.parent),
                retry_no_hit=retry_destinations(path.parent.parent, entries),
            )
        if path.exists():
            with path.open(encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    acc = accession(row["accession"])
                    if (
                        acc in rules
                        or row["status"] not in {"excluded", "deferred"}
                        or not row["reason"]
                    ):
                        raise ValueError(
                            f"Invalid or duplicate curation decision for {acc}"
                        )
                    rules[acc] = (row["status"], row["reason"])
        return cls(rules)

    def quality(self, seq):
        reasons = []
        if (
            sum(b not in "ACGT" for b in seq) * self.ambiguity_limit.denominator
            > len(seq) * self.ambiguity_limit.numerator
        ):
            reasons.append("ambiguity_over_0.5pct")
        try:
            _, _, possible_stops = coding_translation(seq)
        except InvalidORF1 as exc:
            reasons.append("invalid_orf1: " + str(exc))
        else:
            if possible_stops:
                stops = {
                    seq[i : i + 3]
                    for i in range(0, len(seq) - 3, 3)
                    if "*" in amino_options(seq[i : i + 3])
                }
                if "NNN" in stops:
                    reasons.append("unresolved_NNN")
                if stops - {"NNN"}:
                    reasons.append("possible_internal_stop")
        return reasons
