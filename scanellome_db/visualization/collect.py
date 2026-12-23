"""Collect and validate all records needed for a genus tree."""

from collections import Counter
import csv
import hashlib
from pathlib import Path
import re

from ..config import GENERA as GENUS_NAMES, GROUPS, genus_directories
from ..mirror_catalog import require_publishable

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
            for row in sorted(report["issues"], key=lambda item: item.get("severity") != "error")[:12]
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


def tip_digest(keys):
    return hashlib.sha256("\n".join(sorted(keys)).encode("ascii")).hexdigest()


def _inspect(repo, genus, release):
    from ..core import accession
    from ..metadata import group_name, individual_accession, species_name
    from ..registry import BLOCKED, history_path, migrate_bytes, parse
    from .protein import ORF1Error, translate_public

    repo = Path(repo).resolve()
    issues, warnings = [], []
    omitted, acg, ambiguous = set(), set(), set()
    seqs, species, groups, reps = {}, {}, {}, {}
    database_files = 0

    def add(code, path, detail, key="", *, severity="omit"):
        path = Path(path)
        try:
            label = str(path.relative_to(repo))
        except ValueError:
            label = str(path)
        detail = str(detail).replace(str(repo) + "/", "")
        if severity == "omit" and key:
            omitted.add(key)
        target = warnings if severity == "warning" else issues
        target.append(dict(code=code, accession=key, path=label, detail=detail, severity=severity))

    def read(path):
        individual = path.parent != repo / "FASTA"
        if path.is_symlink() or path.parent.is_symlink():
            add("unsafe_path", path, "Symlink in FASTA path", severity="error")
            return []
        try:
            blocks = _blocks(path)
        except (OSError, UnicodeError, ValueError) as exc:
            if not individual or isinstance(exc, OSError):
                add("invalid_fasta", path, exc, severity="error")
            else:
                add("invalid_fasta", path, exc, path.name.split(".")[0])
            return []
        if individual and len(blocks) != 1:
            add("record_count", path, "Expected one FASTA record per database file", path.name.split(".")[0])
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
        add("database_layout", repo / "src", exc, severity="error")
        roots = []
    try:
        history = history_path(repo / "src")
        data = history.read_bytes() if history.name == "accessions.tsv" else migrate_bytes(repo)
        registry = parse(data)
    except (OSError, UnicodeError, ValueError, csv.Error) as exc:
        add("invalid_registry", repo / "src", exc, severity="error")
        registry = {}

    for root in roots:
        group = root.name.removeprefix("db_" + genus).lstrip("-") or "NA"
        try:
            annotated_group = group_name(genus, root.name)
        except ValueError as exc:
            add("unknown_group", root, exc, severity="error")
            annotated_group = None
        for path in sorted(root.glob("*/*.fasta")):
            database_files += 1
            entries = read(path)
            if not entries:
                continue
            key, tags, seq = entries[0]
            if key != individual_accession(genus, path):
                add("accession_filename", path, "Filename differs from FASTA accession", key)
            if key in seqs:
                add("duplicate_accession", path, "Accession occurs more than once in the genus", key)
                continue
            taxon = species_name(genus, path.parent.name)
            if tags.get("GENUS", genus) != genus or tags.get("SPECIES", taxon) != taxon:
                add("database_assignment", path, "GENUS or SPECIES differs from its directory", key)
            if genus in GROUPS and tags.get("GROUP", annotated_group) != annotated_group:
                add("database_group", path, "GROUP differs from its directory assignment", key)
            seqs[key], species[key] = seq, taxon
            if genus in GROUPS:
                groups[key] = group
            entry = registry.get(accession(key))
            if entry is not None and entry.status in BLOCKED:
                add("blocked_accession", path, f"{entry.status}: {entry.reason}", key)
            try:
                peptide, _ = translate_public(seq, key)
                if seq.startswith("ACG"):
                    acg.add(key)
                if "X" in peptide:
                    ambiguous.add(key)
                    positions = [str(i) for i, aa in enumerate(peptide, 1) if aa == "X"]
                    add("orf1_ambiguity", path, "X at codons " + ", ".join(positions), key, severity="warning")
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
        if tags.get("GENUS") != genus or tags.get("SPECIES") != species[key]:
            add("representative_assignment", rep_path, "GENUS or SPECIES differs from the database", key)
        if genus in GROUPS:
            try:
                expected = group_name(genus, "db_" + genus + "-" + groups[key])
            except ValueError:
                continue
            if tags.get("GROUP") != expected:
                add("representative_group", rep_path, f"Expected GROUP={expected} for directory group {groups[key]}", key)
    # Public trees also read individual files that are absent from the release FASTA.
    try:
        require_publishable(seqs.keys() | reps.keys())
    except ValueError as exc:
        add("publication_scope", repo / "src", exc, severity="error")
    kept = {key: seq for key, seq in seqs.items() if key not in omitted}
    stars = reps.keys() & kept.keys()
    taxa = {species[key] for key in kept}
    represented = {species[key] for key in stars}
    for taxon in sorted(taxa - represented):
        add("species_without_representative", rep_path, taxon.removeprefix(genus + "_"), severity="warning")
    if not kept:
        add("empty_database", repo / "src", "No usable FASTA records for this genus", severity="error")
    if not reps:
        add("empty_representatives", rep_path, "No readable representative FASTA records", severity="error")
    elif not reps.keys() & seqs.keys():
        add("unrelated_release", rep_path, "No accession in common with this database", severity="error")

    warnings = [row for row in warnings if row["accession"] not in omitted]
    issues.sort(key=lambda row: (row["path"], row["accession"], row["code"], row["detail"]))
    group_counts = dict(sorted(Counter(groups[key] for key in kept if key in groups).items()))
    review = dict(
        database_files=database_files, released_representatives=len(reps),
        omitted_files=database_files - len(kept),
        omitted_representatives=sorted(reps.keys() - stars),
        acg_starts=len(acg & kept.keys()), with_x=len(ambiguous & kept.keys()),
        exclusions=[
            dict(accession=row["accession"], code=row["code"])
            for row in issues if row["severity"] == "omit"
        ],
    )
    errors = sum(row["severity"] == "error" for row in issues)
    report = dict(
        schema="scanellome-tree-inputs-v2", genus=genus, version=release, ready=not errors,
        counts=dict(
            database_files=database_files, sequences=len(seqs), representatives=len(reps),
            included_sequences=len(kept), included_representatives=len(stars),
            species=len(taxa), unique_sequences=len(set(kept.values())),
            issues=len(issues), errors=errors, warnings=len(warnings),
        ),
        groups=group_counts, issues=issues, warnings=warnings, review=review,
        tips_sha256=tip_digest(kept),
    )
    meta = {
        key: dict(species=species[key].removeprefix(genus + "_"), representative=key in stars)
        for key in sorted(kept)
    }
    for key in kept.keys() & groups.keys():
        meta[key]["group"] = groups[key]
    stats = dict(
        n=len(kept), r=len(stars), sp=len(taxa),
        unique=len(set(kept.values())), rep_version=release, review=review,
    )
    if group_counts:
        stats["groups"] = group_counts
    return report, (canonical_fasta(kept), meta, stats)


def inspect_genus(repo, genus, release):
    """Report included and omitted entries and fatal input errors without aligning sequences or changing files."""
    return _inspect(repo, genus, release)[0]


def read_genus(repo, genus, release):
    """Export validated grouped and ungrouped genera."""
    report, data = _inspect(repo, genus, release)
    if not report["ready"]:
        raise TreeInputError(report)
    return data
