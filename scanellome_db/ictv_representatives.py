"""Optional, accession-level exemplar decisions. ICTV=True alone is a species flag."""
from __future__ import annotations

import csv
import re
from hashlib import sha256
from pathlib import Path

from .candidate_annotations import _group
from .config import GENERA
from .metadata import fields

POLICY = Path("config/ictv_exemplars.tsv")
COLUMNS = ["genus", "ictv_species", "accession", "action", "replaces", "reason"]


def reviewed_terminal_alert(row, record, promotions):
    """Keep the QC report, accepting only the reviewed end of the exact deposited CDS."""
    key = row["accession"]
    if (key != "MH649029" or row["status"] != "short_c_terminus"
            or not promotions or promotions.get(key) != ""):
        return False
    header, sequence = record
    tags = fields(header)
    return (
        header.split(",", 1)[0] == key
        and tags["GENUS"] == "Betatorquevirus"
        and tags["SPECIES"] == "Betatorquevirus_homini33"
        and tags["GROUP"] == "E" and tags["ICTV"] == "True"
        and sha256(sequence.encode()).hexdigest()
        == "90ab7d39d18ab749108661c51c115c2d6b0d85a5afe17fadfcb6c68575ee2588"
    )


def exemplar_rows(root):
    path = root / POLICY
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Refusing a symlink in the ICTV preference path")
    if not path.exists():
        return {}
    planned, seen, retired = {}, set(), set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != COLUMNS:
            raise ValueError(f"Invalid header in {POLICY}")
        for row in rows:
            key, old = row["accession"], row["replaces"]
            action = row["action"]
            if (None in row or None in row.values() or row["genus"] not in GENERA.values()
                    or not row["ictv_species"].startswith(row["genus"] + " ")
                    or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)
                    or key in seen or action not in {"prefer", "replace", "exception"}
                    or (action == "replace") != bool(old)
                    or old and (old in retired or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", old))
                    or not row["reason"].strip()):
                raise ValueError(f"Invalid or duplicate ICTV decision at {POLICY} line {rows.line_num}")
            seen.add(key)
            if old:
                retired.add(old)
            if action != "exception":
                planned[key] = row
    if retired & seen:
        raise ValueError("An ICTV exemplar cannot also be a replacement target")
    return planned


def preferences(root, genus):
    return {key: row["replaces"] for key, row in exemplar_rows(root).items()
            if row["genus"] == genus}


def plan(root, genus, current, protected, members, registry, blocked, ledger):
    from .visualization.protein import ORF1Error, translate_public

    def eligible(key):
        entry = registry.get(key)
        return (key in current and entry and entry.status == "integrated"
                and entry.in_database and key not in blocked)

    promotions = {}
    for key, old in preferences(root, genus).items():
        if key in protected or not eligible(key):
            continue
        header, sequence = current[key]
        tags = fields(header)
        if tags["GENUS"] != genus or tags["ICTV"] != "True":
            raise ValueError("Check species metadata for ICTV exemplar " + key)
        try:
            translate_public(sequence, key)
        except ORF1Error as exc:
            print(f"Skipping ICTV preference for {key}: {exc.code}")
            continue
        if old:
            if old not in protected or not eligible(old):
                print(f"Skipping ICTV preference for {key}: {old} no longer active")
                continue
            linked = members.get(key, {})
            if linked.get("status") == "eligible" and linked.get("representative") not in (old, None):
                raise ValueError(f"Cluster of {key} changed; review the replacement of {old}")
            if any(old in ledger.get(bucket, {}) for bucket in ("rules", "hosts", "ictv_corrections", "species_corrections")):
                raise ValueError(f"Review annotations before replacing {old}")
            for record in (protected[old], current[old]):
                other = fields(record[0])
                if (_group(tags) != _group(other)
                        or any(tags[k] != other[k] for k in ("GENUS", "SPECIES"))
                        or record[1] != protected[old][1]):
                    raise ValueError(f"Incompatible ICTV replacement: {key} for {old}")
        promotions[key] = old
    return promotions


def remember(review, swaps, published, retained, members):
    for new, old in swaps.items():
        if not old or new not in retained or old in retained:
            continue
        member = members[old]
        if member["status"] != "eligible" or member["representative"] not in retained:
            raise ValueError(f"Missing coverage after replacing {old}")
        if old in published:
            review.setdefault("representative_replacements", {})[old] = {
                "exemplar": new,
                "published_sha256": sha256("\n".join(published[old]).encode()).hexdigest(),
                "sequence_sha256": member["sequence_sha256"],
            }


def replaced(key, published, protected, members, review, restored):
    change = review.get("representative_replacements", {}).get(key)
    member = members.get(key, {})
    active = member.get("status") == "eligible" and member.get("representative") in protected
    restoring = (key in restored and member.get("status") == "excluded"
                 and restored[key]["sequence_sha256"] == member.get("sequence_sha256"))
    return bool(change and key not in protected and change["exemplar"] in members
                and (active or restoring)
                and member.get("sequence_sha256") == change["sequence_sha256"]
                and change["published_sha256"] == sha256("\n".join(published).encode()).hexdigest())
