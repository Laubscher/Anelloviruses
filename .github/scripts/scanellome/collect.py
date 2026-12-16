#!/usr/bin/env python3
import re

GENERA = (
    "Hetorquevirus",
    "Sadetorquevirus",
    "Yodtorquevirus",
    "Lamedtorquevirus",
    "Memtorquevirus",
    "Samektorquevirus",
)


def canonical_fasta(records):
    return "".join(f">{key}\n{records[key]}\n" for key in sorted(records)).encode("ascii")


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
    root = repo / "src" / f"db_{genus}-NA"
    if any((repo / name).is_symlink() for name in ("src", "FASTA")):
        raise ValueError("Unexpected link in source directory")
    if root.is_symlink() or not root.is_dir():
        raise ValueError(f"Missing species directory {root}")
    seqs, species, reps = {}, {}, {}
    for directory in sorted(root.iterdir()):
        if directory.is_symlink():
            raise ValueError(f"Unexpected link at {directory}")
        if not directory.is_dir():
            if directory.suffix.lower() in (".fa", ".fasta", ".fna"):
                raise ValueError(f"Missing species folder for {directory}")
            continue
        match = re.fullmatch(genus + r"-([a-z][a-z0-9]*)", directory.name)
        if not match:
            raise ValueError(f"Unexpected species folder {directory}")
        name = match[1]
        paths = sorted(directory.glob("*.fasta"))
        if not paths:
            raise ValueError(f"No FASTA files found in {directory}")
        for path in paths:
            entries = list(records(path))
            if len(entries) != 1 or entries[0][0] != path.stem:
                raise ValueError(f"Expected only accession {path.stem} in {path}")
            key, tags, seq = entries[0]
            if key in seqs:
                raise ValueError(f"Duplicate accession {key} in {genus}")
            taxon = f"{genus}_{name}"
            if tags.get("GENUS", genus) != genus or tags.get("SPECIES", taxon) != taxon:
                raise ValueError(f"Species assignment mismatch in {path}")
            seqs[key], species[key] = seq, name

    version = release
    rep_path = repo / "FASTA" / f"{genus}_{release}.fasta"
    for key, tags, seq in records(rep_path):
        if key in reps or seqs.get(key) != seq:
            raise ValueError(f"Duplicate, missing or altered representative {key} in {rep_path}")
        if tags.get("GENUS") != genus or tags.get("SPECIES") != f"{genus}_{species[key]}":
            raise ValueError(f"Representative taxonomy mismatch for {key} in {rep_path}")
        reps[key] = seq
    if set(species.values()) != {species[acc] for acc in reps}:
        raise ValueError(f"Species missing a representative in {genus}")
    meta = {k: {"species": species[k], "representative": k in reps} for k in sorted(seqs)}
    stats = dict(
        n=len(seqs),
        r=len(reps),
        sp=len(set(species.values())),
        unique=len(set(seqs.values())),
        rep_version=version,
    )
    return canonical_fasta(seqs), meta, stats
