"""Account for history-only accessions without reopening curation decisions."""
from collections import defaultdict
import csv

from ..core import accession, digest, read_fasta, write_tsv
from ..registry import parse


REPORT = "history_only.tsv"
FIELDS = ("accession", "reason", "source", "matched_searches", "reference_files")


def _matches(info, historical):
    found = defaultdict(set)
    for genus, rows in info["searches"].items():
        for key in rows["all"]["ids"]:
            root = accession(key)
            if root in historical:
                found[root].add(genus)
    return {key: ",".join(sorted(genera)) for key, genera in found.items()}


def write_history(repo, folder, info):
    if repo.history.name != "accessions.tsv":
        return
    entries = parse(repo.history.read_bytes())
    historical = {a for a, row in entries.items() if row.status == "history_only"}
    references = defaultdict(set)
    catalogues = list(repo.fasta.glob("*.fasta"))
    catalogues.extend((repo.root / "candidates").glob("*/representatives.fasta"))
    if historical:
        for path in sorted(catalogues):
            if path.is_symlink() or path.parent.is_symlink():
                raise ValueError("Invalid reference path for history audit")
            for header, _ in read_fasta(path):
                key = accession(header)
                if key in historical:
                    references[key].add(path.relative_to(repo.root).as_posix())
    found = _matches(info, historical)
    target = folder / REPORT
    write_tsv(target, FIELDS,
              [(key, entries[key].reason, entries[key].source, found.get(key, ""),
                ",".join(sorted(references.get(key, ())))) for key in sorted(historical)])
    info["history_only_sha256"] = digest(target)
    info["history_only_counts"] = dict(total=len(historical), matched=len(found),
                                       in_reference_files=len(references))
    print("Historical accessions (retained for review)", info["history_only_counts"], flush=True)


def check_history(repo, folder, info):
    """Validate the saved history audit without rewriting it or reopening decisions."""
    if (repo.history.name != "accessions.tsv" and "history_only_sha256" not in info
            and "history_only_counts" not in info):
        return
    path = folder / REPORT
    if path.is_symlink() or not path.is_file() or digest(path) != info.get("history_only_sha256"):
        raise ValueError("Missing or changed history_only.tsv")
    keys, matches, references = set(), {}, 0
    with path.open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        if tuple(next(rows, [])) != FIELDS:
            raise ValueError("Invalid history_only.tsv columns")
        for row in rows:
            if len(row) != len(FIELDS):
                raise ValueError("Malformed history_only.tsv row")
            key, reason, source, matched, files = row
            if not key or key != accession(key) or key in keys or not reason.strip() or not source.strip():
                raise ValueError("Invalid history_only.tsv accession or provenance")
            keys.add(key)
            if matched:
                matches[key] = matched
            references += bool(files)
    counts = dict(total=len(keys), matched=len(matches), in_reference_files=references)
    if (matches != _matches(info, keys) or info.get("history_only_counts") != counts
            or any(type(n) is not int for n in info["history_only_counts"].values())):
        raise ValueError("Inconsistent history_only.tsv summary")
