"""Collect and validate all records needed for a genus tree."""

from collections import Counter
from pathlib import Path
import re

from ..config import GENERA as GENUS_NAMES, GROUPS, genus_directories

GENERA = tuple(GENUS_NAMES.values())


class TreeInputError(ValueError):
    def __init__(self, report):
        self.report = report
        lines = [
            f"Tree input review required for {report['genus']}: "
            f"{len(report['issues'])} issue(s)."
        ]
        lines.extend(
            f"- {row['code']}: {row['accession'] or row['path']}: {row['detail']}"
            for row in report["issues"][:12]
        )
        if len(report["issues"]) > 12:
            lines.append(
                f"- {len(report['issues']) - 12} additional issue(s); "
                "see the complete input report."
            )
        super().__init__("\n".join(lines))


def canonical_fasta(records):
    return "".join(f">{key}\n{records[key]}\n" for key in sorted(records)).encode(
        "ascii"
    )


def _blocks(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular FASTA file at {path}")
    raw = path.read_text(encoding="utf-8-sig").strip()
    if not raw.startswith(">"):
        raise ValueError(f"Empty or malformed FASTA at {path}")
    return raw[1:].split("\n>")


def _record(block, path):
    lines = block.splitlines()
    fields = lines[0].split(",") if lines else [""]
    key = fields[0]
    if not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9](?:\.[0-9]+)?", key):
        raise ValueError(f"Invalid accession {key!r} at {path}")
    tags = {}
    for item in fields[1:]:
        name, eq, value = item.partition("=")
        if not eq or not name or not value or name in tags:
            raise ValueError(f"Invalid metadata for {key} at {path}")
        tags[name] = value
    seq = "".join(x.strip() for x in lines[1:]).upper()
    if not re.fullmatch("[ACGTRYSWKMBDHVN]+", seq):
        raise ValueError(f"Expected an ungapped sequence for {key} at {path}")
    return key, tags, seq


def records(path):
    for block in _blocks(path):
        yield _record(block, path)


def _inspect(repo, genus, release):
    from ..core import accession
    from ..metadata import group_name, species_name
    from ..registry import BLOCKED, history_path, migrate_bytes, parse
    from .protein import ORF1Error, translate_orf1

    repo = Path(repo).resolve()
    issues = []
    seqs, species, groups, reps = {}, {}, {}, {}
    database_files = 0

    def add(code, path, detail, key=""):
        path = Path(path)
        try:
            label = str(path.relative_to(repo))
        except ValueError:
            label = str(path)
        detail = str(detail).replace(str(repo) + "/", "")
        issues.append(dict(code=code, accession=key, path=label, detail=detail))

    def read(path):
        if path.parent.is_symlink():
            add("unsafe_path", path, "FASTA parent directory is a symlink")
            return []
        try:
            blocks = _blocks(path)
        except (OSError, UnicodeError, ValueError) as exc:
            add("invalid_fasta", path, exc)
            return []
        rows = []
        for block in blocks:
            try:
                rows.append(_record(block, path))
            except ValueError as exc:
                key = block.splitlines()[0].split(",")[0] if block else ""
                add("invalid_fasta", path, exc, key)
        return rows

    if genus not in GENERA or not re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*", release):
        raise ValueError("Unsupported tree release")
    try:
        roots = genus_directories(repo / "src", genus)
    except (OSError, ValueError) as exc:
        add("database_layout", repo / "src", exc)
        roots = []
    try:
        history = history_path(repo / "src")
        data = history.read_bytes() if history.name == "accessions.tsv" else migrate_bytes(repo)
        registry = parse(data)
    except (OSError, UnicodeError, ValueError) as exc:
        add("invalid_registry", repo / "src", exc)
        registry = {}

    for root in roots:
        group = root.name.removeprefix("db_" + genus).lstrip("-") or "NA"
        try:
            annotated_group = group_name(genus, root.name)
        except ValueError as exc:
            add("unknown_group", root, exc)
            annotated_group = None
        for path in sorted(root.glob("*/*.fasta")):
            database_files += 1
            entries = read(path)
            if len(entries) != 1:
                if entries:
                    add("record_count", path, "Expected one FASTA record per database file")
                continue
            key, tags, seq = entries[0]
            if key != path.name.split(".")[0]:
                add("accession_filename", path, "Filename differs from FASTA accession", key)
            if key in seqs:
                add("duplicate_accession", path, "Accession occurs more than once in the genus", key)
                continue
            taxon = species_name(genus, path.parent.name)
            if tags.get("GENUS", genus) != genus or tags.get("SPECIES", taxon) != taxon:
                add("database_assignment", path, "GENUS or SPECIES differs from its directory", key)
            if genus in GROUPS and tags.get("GROUP", annotated_group) != annotated_group:
                add("database_group", path, "GROUP differs from its directory assignment", key)
            seqs[key], species[key] = seq, taxon.removeprefix(genus + "_")
            if genus in GROUPS:
                groups[key] = group
            entry = registry.get(accession(key))
            if entry is not None and entry.status in BLOCKED:
                add("blocked_accession", path, f"{entry.status}: {entry.reason}", key)
            try:
                translate_orf1(seq, key)
            except ORF1Error as exc:
                add(exc.code, path, exc, key)

    rep_path = repo / "FASTA" / f"{genus}_{release}.fasta"
    for key, tags, seq in read(rep_path):
        if key in reps:
            add("duplicate_representative", rep_path, "Repeated representative accession", key)
            continue
        reps[key] = seq
        if key not in seqs:
            add("missing_representative", rep_path, "Representative is absent from the database", key)
            entry = registry.get(accession(key))
            if entry is not None and entry.status in BLOCKED:
                add("blocked_accession", rep_path, f"{entry.status}: {entry.reason}", key)
            continue
        if seqs[key] != seq:
            add("representative_sequence", rep_path, "Representative sequence differs from the database", key)
        if tags.get("GENUS") != genus or tags.get("SPECIES") != f"{genus}_{species[key]}":
            add("representative_assignment", rep_path, "GENUS or SPECIES differs from the database", key)
        if genus in GROUPS:
            try:
                expected = group_name(genus, "db_" + genus + "-" + groups[key])
            except ValueError:
                continue
            if tags.get("GROUP") != expected:
                add("representative_group", rep_path, f"Expected GROUP={expected} for directory group {groups[key]}", key)
    represented = {species[key] for key in reps if key in species}
    for taxon in sorted(set(species.values()) - represented):
        add("species_without_representative", rep_path, taxon)
    if not seqs:
        add("empty_database", repo / "src", "No usable FASTA records for this genus")
    if not reps:
        add("empty_representatives", rep_path, "No usable representative FASTA records")
    issues.sort(key=lambda row: (row["path"], row["accession"], row["code"], row["detail"]))
    group_counts = dict(sorted(Counter(groups.values()).items()))
    report = dict(
        schema="scanellome-tree-inputs-v1",
        genus=genus,
        version=release,
        ready=not issues,
        counts=dict(
            database_files=database_files,
            sequences=len(seqs),
            representatives=len(reps),
            species=len(set(species.values())),
            unique_sequences=len(set(seqs.values())),
            issues=len(issues),
        ),
        groups=group_counts,
        issues=issues,
    )
    meta = {
        key: dict(species=species[key], representative=key in reps)
        for key in sorted(seqs)
    }
    for key, group in groups.items():
        meta[key]["group"] = group
    stats = dict(
        n=len(seqs), r=len(reps), sp=len(set(species.values())),
        unique=len(set(seqs.values())), rep_version=release,
    )
    if group_counts:
        stats["groups"] = group_counts
    return report, (canonical_fasta(seqs), meta, stats)


def inspect_genus(repo, genus, release):
    """Return all input blockers without aligning sequences or changing files."""
    return _inspect(repo, genus, release)[0]


def read_genus(repo, genus, release):
    """Export validated grouped and ungrouped genera."""
    report, data = _inspect(repo, genus, release)
    if not report["ready"]:
        raise TreeInputError(report)
    return data
