"""One record per accession. File presence and curation status are independent."""

from collections import defaultdict
import csv
from dataclasses import dataclass
import io
import json
from pathlib import Path
import re

from .core import accession, atomic_bytes, fasta_accessions

HEADER = ("accession", "status", "reason", "in_database", "in_history", "source")
BLOCKED = {"review", "deferred", "excluded"}
STATES = BLOCKED | {"integrated", "history_only", "processed"}
LEGACY = {
    "AC_badORF.txt": "invalid_orf",
    "AC_duplicates.txt": "duplicate",
    "AC_recombinant_suspect.txt": "suspected_recombinant",
    "AC_stop_possible_Alpha_2026_1.txt": "possible_stop",
    "Patent_or_SYNT_AC.txt": "patent_or_synthetic",
}
REASONS = {
    "alpha_2026_1_historical_patent": "patent",
    "alpha_2026_1_patent": "patent",
    "alpha_2026_1_ambiguity": "ambiguous_bases",
    "alpha_2026_1_stop": "stop_flag",
    "alpha_2026_1_under_review": "manual_review",
    "alpha_2026_1_deferred": "deferred",
    "no_complete_ORF": "no_complete_orf1",
    "ambiguity_over_0.5pct": "excess_ambiguity",
}


@dataclass(frozen=True)
class Entry:
    status: str
    reason: str
    in_database: bool
    in_history: bool
    source: str


PENDING_TAXONOMY = "pending_taxonomy"
SHORT_ORF1_SOURCE = "apply|orf1_minimum_1500="


def release_entry(species):
    reason = PENDING_TAXONOMY if species.startswith("Unclassified-") else "manual_release"
    return Entry("integrated", reason, True, True, "candidate_review")


def history_path(src):
    path = Path(src) / "accessions.tsv"
    if path.is_symlink():
        raise ValueError("The accession registry cannot be a symlink")
    return path if path.exists() else Path(src) / "acc.csv"


def parse(data):
    reader = csv.reader(
        io.StringIO(data.decode("utf-8-sig")), delimiter="\t", strict=True
    )
    if tuple(next(reader, [])) != HEADER:
        raise ValueError("Invalid accession registry header")
    entries = {}
    for row in reader:
        if len(row) != len(HEADER):
            raise ValueError(f"Malformed registry row {reader.line_num}")
        key, status, reason, present, history, source = row
        if (
            not key
            or key != accession(key)
            or key in entries
            or status not in STATES
            or present not in {"0", "1"}
            or history not in {"0", "1"}
            or not source.strip()
            or not reason.strip()
            or any(ch in reason + source for ch in "\r\n\t")
            or (status == "integrated" and present != "1")
            or (status == "history_only" and (present != "0" or history != "1"))
        ):
            raise ValueError(
                f"Invalid or duplicate registry entry on row {reader.line_num} - {key}"
            )
        entries[key] = Entry(status, reason, present == "1", history == "1", source)
    return entries


def encode(entries):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(HEADER)
    for key, item in sorted(entries.items()):
        writer.writerow(
            (
                key,
                item.status,
                item.reason,
                int(item.in_database),
                int(item.in_history),
                item.source,
            )
        )
    data = out.getvalue().encode()
    if parse(data) != entries:
        raise ValueError("Registry export did not round-trip")
    return data


def ids(path):
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            yield accession(line.strip())


def as_dictionary(entries):
    """Return the public accession-keyed representation of the TSV records."""
    return {
        key: {
            "status": item.status,
            "reasons": item.reason.split("|"),
            "in_database": item.in_database,
            "in_history": item.in_history,
            "sources": item.source.split("|"),
        }
        for key, item in sorted(entries.items())
    }


def json_bytes(data):
    """Derive JSON from validated TSV bytes; JSON is never a curation input."""
    records = as_dictionary(parse(data))
    lines = [
        json.dumps(key) + ": " + json.dumps(row, separators=(",", ":"))
        for key, row in records.items()
    ]
    return ("{\n" + ",\n".join("  " + row for row in lines) + "\n}\n").encode()


def refresh_json(src):
    """Atomically refresh the derived lookup. The caller must hold the src lock."""
    src = Path(src)
    source = history_path(src)
    if source.name != "accessions.tsv":
        raise ValueError("A TSV accession registry is required")
    target = src / "accessions.json"
    if target.is_symlink():
        raise ValueError("The derived JSON cannot be a symlink")
    data = json_bytes(source.read_bytes())
    if not target.exists() or target.read_bytes() != data:
        atomic_bytes(target, data)
    return target


def render_lookup(data):
    """Build a portable offline viewer from the current canonical TSV."""
    from importlib.resources import files

    template = (
        files("scanellome_db").joinpath("accessions.html").read_text(encoding="utf-8")
    )
    if template.count("@@REGISTRY@@") != 1:
        raise ValueError("Invalid accession viewer template")
    return template.replace(
        "@@REGISTRY@@", json_bytes(data).decode().replace("<", "\\u003c")
    )


def migrate_bytes(root):
    root = Path(root)
    src = root / "src"
    archive = root / "archive/accessions"
    legacy = src if (src / "acc.csv").is_file() else archive
    curated = (
        root / "config/curation.tsv" if legacy == src else archive / "curation.tsv"
    )
    history = set(ids(legacy / "acc.csv"))
    present = set()
    for path in src.glob("db_*/*/*.fasta"):
        if not path.parents[1].name.startswith("db_Group"):
            present.update(fasta_accessions(path))
    sources, reasons, overrides = defaultdict(set), defaultdict(set), {}
    for path in sorted((legacy / "AC_list").glob("*.txt")):
        if path.name not in LEGACY:
            raise ValueError("Unmapped exclusion list - " + path.name)
        for key in ids(path):
            sources[key].add(path.name)
            reasons[key].add(LEGACY[path.name])
    if curated.exists():
        with curated.open(encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            if reader.fieldnames != ["accession", "status", "reason"]:
                raise ValueError("Invalid legacy curation header")
            for row in reader:
                key, status, reason = (
                    accession(row["accession"]),
                    row["status"],
                    row["reason"],
                )
                if key in overrides or status not in BLOCKED or not reason:
                    raise ValueError("Invalid curation rule - " + key)
                overrides[key] = status
                reasons[key].add(REASONS.get(reason, reason))
                sources[key].add("curation.tsv")
    entries = {}
    for key in history | present | set(reasons):
        in_db = key in present
        if key in history:
            sources[key].add("acc.csv")
        if in_db:
            sources[key].add("database")
        if key in reasons:
            status = overrides.get(
                key, "review" if "suspected_recombinant" in reasons[key] else "excluded"
            )
            reason = "|".join(sorted(reasons[key]))
        else:
            status, reason = (
                ("integrated", "record_present")
                if in_db
                else ("history_only", "unknown")
            )
        entries[key] = Entry(
            status, reason, in_db, key in history, "|".join(sorted(sources[key]))
        )
    return encode(entries)


def reason_code(reason):
    values = set()
    for text in reason.split("+"):
        value = REASONS.get(text, text.split(": ", 1)[0])
        values.add(re.sub("[^a-z0-9]+", "_", value.lower()).strip("_") or "unspecified")
    return "|".join(sorted(values))


def update_bytes(before, existing, accepted, no_orf, decisions, *, short_orf1=None):
    entries = parse(before)
    existing, accepted, no_orf = map(set, (existing, accepted, no_orf))
    short_orf1 = {} if short_orf1 is None else short_orf1
    if (not isinstance(short_orf1, dict) or not short_orf1.keys() <= accepted
            or any(not isinstance(v, str) or not re.fullmatch("[0-9a-f]{64}", v)
                   for v in short_orf1.values())):
        raise ValueError("Invalid short ORF1 admission records")
    if accepted & (entries.keys() | existing | no_orf):
        raise ValueError("A new accession already exists or has a conflicting decision")
    if no_orf & existing:
        raise ValueError("A record without a complete ORF is already in the database")
    for key in (existing | accepted) - entries.keys():
        source = "apply" if key in accepted else "database"
        if key in short_orf1:
            source = SHORT_ORF1_SOURCE + short_orf1[key]
        entries[key] = Entry("integrated", "record_present", True, True, source)
    pending = {}
    for key, status, reason in decisions:
        key = accession(key)
        if status not in BLOCKED | {"processed"} or not reason or key in accepted:
            raise ValueError("Inconsistent decision for " + key)
        if status == "processed" and key not in no_orf:
            raise ValueError("Unmatched processed record - " + key)
        if key in no_orf and status != "processed":
            raise ValueError("Conflicting status for " + key)
        if key in entries:
            continue
        item = Entry(status, reason_code(reason), False, status == "processed", "apply")
        if key in pending and item != pending[key]:
            raise ValueError("Conflicting decisions for " + key)
        pending[key] = item
    for key in no_orf - entries.keys():
        pending[key] = Entry("processed", "no_complete_orf1", False, True, "apply")
    entries.update(pending)
    return encode(entries)
