#!/usr/bin/env python3
import re

from ..config import GENERA as GENUS_NAMES, genus_directories

GENERA = tuple(GENUS_NAMES.values())


def canonical_fasta(records):
    return "".join(f">{key}\n{records[key]}\n" for key in sorted(records)).encode(
        "ascii"
    )


def records(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular FASTA file at {path}")
    raw = path.read_text(encoding="utf-8-sig").strip()
    if not raw.startswith(">"):
        raise ValueError(f"Empty or malformed FASTA at {path}")
    for block in raw[1:].split("\n>"):
        lines = block.splitlines()
        fields = lines[0].split(",") if lines else [""]
        key = fields[0]
        if not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9](?:\.[0-9]+)?", key):
            raise ValueError(f"Invalid accession {key!r} at {path}")
        tags = {}
        for item in fields[1:]:
            name, eq, value = item.partition("=")
            if not eq or not name or name in tags:
                raise ValueError(f"Invalid metadata for {key} at {path}")
            tags[name] = value
        seq = "".join(x.strip() for x in lines[1:]).upper()
        if not re.fullmatch("[ACGTRYSWKMBDHVN]+", seq):
            raise ValueError(f"Expected an ungapped sequence for {key} at {path}")
        yield key, tags, seq


def read_genus(repo, genus, release):
    """Export grouped and ungrouped genera."""
    from ..metadata import species_name

    seqs, species, reps = {}, {}, {}
    for root in genus_directories(repo / "src", genus):
        for path in sorted(root.glob("*/*.fasta")):
            entries = list(records(path))
            if len(entries) != 1 or path.is_symlink() or path.parent.is_symlink():
                raise ValueError(f"Expected an individual FASTA record - {path}")
            key, tags, seq = entries[0]
            if key in seqs or key != path.name.split(".")[0]:
                raise ValueError(f"Inconsistent record ID - {path}")
            taxon = species_name(genus, path.parent.name)
            if tags.get("GENUS", genus) != genus or tags.get("SPECIES", taxon) != taxon:
                raise ValueError(f"Inconsistent assignment - {path}")
            seqs[key], species[key] = seq, taxon.removeprefix(genus + "_")
    rep_path = repo / "FASTA" / f"{genus}_{release}.fasta"
    for key, tags, seq in records(rep_path):
        if key in reps or seqs.get(key) != seq:
            raise ValueError(
                f"Missing or inconsistent representative {key} in {rep_path}"
            )
        if (
            tags.get("GENUS") != genus
            or tags.get("SPECIES") != f"{genus}_{species[key]}"
        ):
            raise ValueError(f"Inconsistent representative assignment - {key}")
        reps[key] = seq
    if set(species.values()) != {species[a] for a in reps}:
        raise ValueError("Species without a representative - " + genus)
    meta = {
        k: {"species": species[k], "representative": k in reps} for k in sorted(seqs)
    }
    stats = dict(
        n=len(seqs),
        r=len(reps),
        sp=len(set(species.values())),
        unique=len(set(seqs.values())),
        rep_version=release,
    )
    return canonical_fasta(seqs), meta, stats
