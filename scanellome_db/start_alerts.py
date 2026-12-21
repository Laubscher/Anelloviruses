"""Display-only ORF1 start advisories for the current candidate pages."""

import csv
from pathlib import Path
import re

from .config import GENERA
from .align import coding_translation
from .start_revision import trimmed


def known_starts(repo):
    root = Path(repo) if repo is not None else Path(__file__).resolve().parents[1]
    path = root / "config" / "alternative_starts.tsv"
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Unexpected link in alternative starts configuration")
    if not path.exists():
        return set()
    known = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != ["species", "codon", "source"]:
            raise ValueError("Invalid alternative starts header")
        for row in rows:
            species, codon = row["species"], row["codon"]
            if (None in row or not (row["source"] or "").strip()
                    or species.partition("_")[0] not in GENERA.values()
                    or not re.fullmatch(r"[A-Za-z]+_[A-Za-z0-9_./-]+", species)
                    or not re.fullmatch("[ACGT]{3}", codon or "") or codon == "ATG"
                    or (species, codon) in known):
                raise ValueError(f"Invalid alternative start on line {rows.line_num}")
            known.add((species, codon))
    return known


def alternatives(sequence, accession):
    """Show only positions accepted by the same validator used on submission."""
    for offset in range(3, len(sequence), 3):
        codon = sequence[offset:offset+3]
        if codon not in {"ATG", "ACG"}:
            continue
        try:
            revision = trimmed(sequence, offset + 1, accession)
            protein, _, _ = coding_translation(revision)
        except ValueError:
            continue
        yield dict(start_nt=offset + 1, codon=codon, preview=protein[:15])


def collect(records, eligible, known, members):
    """A previously observed start alone does not make a species-wide exception."""
    alerts = {}
    for key, (group, species) in eligible.items():
        codon = records[key][0][:3]
        if codon != "ATG" and (species, codon) not in known:
            alerts[key] = dict(
                codon=codon, group=group, species=species,
                options=list(alternatives(records[key][0], key)),
                sequence_sha256=members[key]["sequence_sha256"],
                representative=members[key].get("representative") == key,
            )
    return alerts


def attach(tree, alerts):
    """Mark only editable tips and link the review to an existing aligned tree."""
    context = tree.get("curation_context")
    if not context:
        return
    context = tree["curation_context"] = context.copy()
    context.pop("start_alerts", None)
    tips = tree.get("proposed_metadata", {})
    visible = {key: item["codon"] for key, item in alerts.items()
               if key in tips and key in context.get("starts", {}) and key in context.get("eligible", {})}
    if not visible:
        return
    context["start_alerts"] = visible
    preview = tree.get("preview", {})
    if preview.get("whole_tree") or not all(tree.get("fasta", {}).get(k) for k in ("codons", "aa")):
        return
    group = preview.get("group")
    slug = tree["name"].lower() + ("-" + group.lower() if group else "")
    for key in visible:
        alerts[key]["href"] = f"../{slug}.html?start_alert={key}"
