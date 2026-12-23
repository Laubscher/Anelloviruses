"""Versioned family audit and current external CDS, never an acquisition filter."""

from collections import defaultdict, namedtuple
import csv
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
import re

from ..config import UNCLASSIFIED
from ..core import accession, atomic_bytes, records
from ..mirror_catalog import CATALOGUE, genera, ictv_genus

PATH = "mirror/family.tsv"
DIRECTORY = "mirror/external_genera"
COLUMNS = ("accession_version", "source_genus", "reported_genus", "ictv_genus", "tree_genus",
           "host_class", "decision", "mirror_status", "previous_version", "location",
           "reason", "cds_status", "cds_reason", "nt", "sha256")
Row = namedtuple("Row", COLUMNS)
_PENDING = {"external_taxonomy", "external_exemplar", "discordant_taxonomy", "external_tree_proposal",
            "catalogue_review:Chitorquevirus", "unresolved_taxonomy", "missing_sequence"}
_OTHER = {"KEEP": "primate", "NAMED": "catalogue_genus", "RETRY": "existing_queue", "LEGACY": "unverified_host"}
_HELD = {"no_explicit_cds", "multiple_cds", "partial_cds", "unsupported_cds", "unsupported_location",
         "out_of_bounds", "ambiguous_translation", "invalid_cds", "unverified_translation",
         "unverified_family", "missing_sequence", "unconfirmed_genus", "discordant_taxonomy",
         "unknown_genus", "tree_only"}


def fasta_paths():
    return {DIRECTORY + "/" + g + ".fasta" for g in genera() - CATALOGUE}


def _encode(entries):
    rows = [COLUMNS] + [entries[key] for key in sorted(entries)]
    return "".join("\t".join(row) + "\n" for row in rows).encode("ascii")


def _states(entries, owned):
    """A newer held observation retires its predecessor, even without any CDS."""
    versions = defaultdict(list)
    for key in entries:
        versions[accession(key)].append(key)
    for acc, keys in versions.items():
        keys.sort(key=lambda k: int(k.split(".")[-1]))
        previous = ""
        for key in keys:
            row = entries[key]
            if key != keys[-1]:
                state = "superseded"
            elif acc in owned:
                state = "manual"
            elif row.decision != "PENDING":
                state = "catalogue"
            else:
                state = "current" if row.cds_status == "exported" else "held"
            yield key, row._replace(mirror_status=state, previous_version=previous)
            previous = key


def validate(raw):
    """Require ordered, unique, data-only TSV rows, including on the CI consumer."""
    from .external_panel import _interval

    if not isinstance(raw, bytes):
        raise ValueError("Expected survey registry bytes")
    lines = raw.decode("ascii").splitlines()
    if not lines or tuple(lines[0].split("\t")) != COLUMNS:
        raise ValueError("Invalid survey registry header")
    entries, owned = {}, set()
    external = genera() - CATALOGUE
    for line in lines[1:]:
        fields = line.split("\t")
        if len(fields) != len(COLUMNS):
            raise ValueError("Malformed survey registry row")
        row = Row(*fields)
        key = row.accession_version
        labels = {g for g in (row.reported_genus, row.ictv_genus, row.tree_genus) if g}
        if (not re.fullmatch(r"[A-Z][A-Z0-9_]{0,40}[0-9]\.[1-9][0-9]{0,9}", key)
                or key in entries or row.source_genus not in CATALOGUE | {UNCLASSIFIED}
                or any(not re.fullmatch(r"[A-Z][a-zA-Z0-9-]{0,96}virus", g) for g in labels)
                or row.host_class not in {"non_primate", "primate", "unknown"}
                or (row.reason not in _PENDING | {"catalogue_genus_review"} if row.decision == "PENDING"
                    else _OTHER.get(row.decision) != row.reason)):
            raise ValueError("Invalid or repeated survey registry record")
        if row.cds_status == "exported":
            start, end, _ = _interval(row.location)
            if (row.source_genus != UNCLASSIFIED or len(labels) != 1 or not labels <= external
                    or row.decision != "PENDING" or not (row.reported_genus or row.ictv_genus) or row.cds_reason
                    or not re.fullmatch(r"[1-9][0-9]{0,8}", row.nt) or int(row.nt) % 3
                    or not 6 <= int(row.nt) == end - start
                    or not re.fullmatch(r"[0-9a-f]{64}", row.sha256)):
                raise ValueError("Invalid survey registry CDS")
        elif (row.nt != "0" or row.sha256 or row.location or
              not ((row.cds_status == "held" and row.cds_reason in _HELD)
                   or (row.cds_status == "unavailable" and not row.cds_reason))):
            raise ValueError("Invalid survey registry hold")
        if row.mirror_status == "manual":
            owned.add(accession(key))
        entries[key] = row
    if raw != _encode(entries) or dict(_states(entries, owned)) != entries:
        raise ValueError("Noncanonical survey registry")
    return entries


def _table(path, columns, expected):
    if path.is_symlink() or not path.is_file():
        raise ValueError("Missing survey input")
    data = path.read_bytes()
    if sha256(data).hexdigest() != expected:
        raise ValueError("Changed survey input")
    stream = csv.DictReader(StringIO(data.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    if tuple(stream.fieldnames or ()) != columns:
        raise ValueError("Invalid survey input header")
    seen = set()
    for row in stream:
        key = row.get("accession_version", row.get("accession"))
        if key in seen or None in row or None in row.values():
            raise ValueError("Duplicate or malformed survey observation")
        seen.add(key)
        yield row


def _observations(snapshot, known):
    from .external_fasta import COLUMNS as EXTERNAL, FOLDER, verify_external
    from .family import COLUMNS as SURVEY, REPORT

    meta = snapshot / "snapshot.json"
    if snapshot.is_symlink() or meta.is_symlink() or not meta.is_file():
        raise ValueError("Missing survey snapshot")
    info = json.loads(meta.read_bytes())
    if info.get("status") != "complete" or not info.get("family_survey"):
        raise ValueError("Expected completed family survey")
    verify_external(snapshot, info)
    exports = {}
    if FOLDER in info:
        expected = info[FOLDER]["files"]["manifest.tsv"]
        exports = {r["accession_version"]: r for r in _table(snapshot / FOLDER / "manifest.tsv", EXTERNAL, expected)}
    for row in _table(snapshot / REPORT, SURVEY, info.get("family_survey_sha256")):
        key, source, reported = row["accession"], row["source_genus"], row["reported_genus"]
        ref, detail = ictv_genus(key), exports.pop(key, None)
        tree, location, status, why, nt, checksum = "", "", "unavailable", "", "0", ""
        if detail:
            if row["decision"] != "PENDING" or detail["ictv_genus"] != ref or any(
                    detail[k] != row[k] for k in ("source_genus", "reported_genus", "host_class")):
                raise ValueError("External manifest differs from family survey")
            tree, location, status, why, nt, checksum = (
                detail[k] for k in ("tree_genus", "location", "status", "reason", "nt", "sha256"))
        elif accession(key) not in known and (
                row["decision"] != "PENDING" or row["reason"] not in _PENDING
                or reported in CATALOGUE or ref in CATALOGUE):
            continue
        yield key, Row(key, source, reported, ref, tree, row["host_class"], row["decision"],
                       "", "", location, row["reason"], status, why, nt, checksum)
    if exports:
        raise ValueError("Unmatched external survey records")


def _render(entries, sequences):
    from .external_panel import _feature, _translation

    files = defaultdict(list)
    for key, row in sorted(entries.items()):
        if row.mirror_status != "current":
            continue
        genus = row.reported_genus or row.ictv_genus
        seq = sequences.get(key)
        if (not seq or str(len(seq)) != row.nt or sha256(seq.encode("ascii")).hexdigest() != row.sha256):
            raise ValueError("Missing or changed external CDS")
        _translation(seq)
        header = f"{key},GENUS={genus},FEATURE={_feature(genus)},SOURCE=GenBank,SCOPE=external_survey"
        files[f"{DIRECTORY}/{genus}.fasta"].append(f">{header}\n{seq}\n")
    return {name: "".join(rows).encode("ascii") for name, rows in files.items()}


def _checked_sequences(entries, files):
    sequences = {}
    for name, raw in files.items():
        if name not in fasta_paths():
            raise ValueError("Invalid external FASTA path")
        for header, seq in records(raw.decode("ascii")):
            key = header.split(",", 1)[0]
            if key in sequences:
                raise ValueError("Duplicate external accession")
            sequences[key] = seq
    if _render(entries, sequences) != files:
        raise ValueError("External FASTA differs from survey registry")
    return sequences


def _files(directory, *, survey=False):
    if directory.is_symlink():
        raise ValueError("Invalid external survey directory")
    if not directory.exists():
        return {}
    contents = {}
    for path in directory.iterdir():
        if survey and path.name in {"summary.tsv", "manifest.tsv"}:
            continue
        name = DIRECTORY + "/" + path.name
        if name not in fasta_paths() or path.is_symlink() or not path.is_file() or path.stat().st_mode & 0o111:
            raise ValueError("Invalid external survey file")
        contents[name] = path.read_bytes()
    return contents


def _write(root, before, after):
    """Validate before writing and restore the previous file set on failure."""
    written = []
    try:
        for name in sorted(set(before) | set(after), key=lambda n: (n == PATH, n)):
            if before.get(name) == after.get(name):
                continue
            path = root / name
            if name in after:
                path.parent.mkdir(parents=True, exist_ok=True)
                atomic_bytes(path, after[name])
            else:
                path.unlink()
            written.append(name)
    except BaseException:
        for name in reversed(written):
            if name in before:
                atomic_bytes(root / name, before[name])
            else:
                (root / name).unlink(missing_ok=True)
        raise


def persist(root, snapshot, *, owned=()):
    """Keep each version's last observation and at most one active CDS per accession."""
    root, snapshot = Path(root), Path(snapshot)
    path = root / PATH
    if path.parent.is_symlink() or path.is_symlink():
        raise ValueError("Invalid survey registry path")
    before = _files(root / DIRECTORY)
    entries = validate(path.read_bytes()) if path.exists() else {}
    sequences = _checked_sequences(entries, before)
    if path.exists():
        before[PATH] = path.read_bytes()
    observed = dict(_observations(snapshot, {accession(k) for k in entries}))
    additions = dict(_states(observed, set()))
    if validate(_encode(additions)) != additions:
        raise ValueError("Invalid survey field boundaries")
    sequences.update(_checked_sequences(additions, _files(snapshot / "external_genera", survey=True)))
    entries.update(observed)
    owners = {accession(key) for key in owned}
    entries = dict(_states(entries, owners))
    if any(row.mirror_status == "current" and accession(key) in owners for key, row in entries.items()):
        raise ValueError("Manual and automatic survey records overlap")
    if entries:
        raw = _encode(entries)
        validate(raw)
        after = _render(entries, sequences)
        after[PATH] = raw
        _write(root, before, after)
    return len(entries)


def verify_delta(repo, base, names, payload):
    """Reconstruct the complete mirror from trusted Git and sparse data-only changes."""
    from ..candidate_actions import git, _candidate_file

    prior = {}
    for entry in git(repo, "ls-tree", "-rz", base, "--", PATH, DIRECTORY).split(b"\0"):
        if not entry:
            continue
        attrs, name = entry.decode().split("\t", 1)
        if not attrs.startswith("100644 blob ") or name not in fasta_paths() | {PATH}:
            raise ValueError("Unexpected prior survey file")
        prior[name] = git(repo, "show", base + ":" + name)
    previous = validate(prior[PATH]) if PATH in prior else {}
    current = dict(prior)
    for name in names:
        if name not in fasta_paths() | {PATH}:
            raise ValueError("Unexpected survey write")
        path = _candidate_file(payload, name)
        if path is None:
            if name == PATH or name not in prior:
                raise ValueError("Unexpected survey deletion")
            del current[name]
        elif path.stat().st_mode & 0o111:
            raise ValueError("Executable survey data")
        else:
            current[name] = path.read_bytes()
    if PATH not in current:
        raise ValueError("Missing survey registry")
    entries = validate(current.pop(PATH))
    if not previous.keys() <= entries.keys():
        raise ValueError("Lost survey observations")
    _checked_sequences(entries, current)
