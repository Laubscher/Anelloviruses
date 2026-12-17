"""Read-only inventory of the local database."""

from .config import GENERA, genus_directories
from .core import inventory


def database_status(repo):
    by_genus, all_ids, history, excluded = inventory(repo.src)
    result = []
    for genus in GENERA.values():
        ids = by_genus.get(genus, set())
        roots = genus_directories(repo.src, genus) if ids else []
        result.append(
            dict(
                genus=genus,
                sequences=len(ids),
                species=sum(
                    len([p for p in root.iterdir() if p.is_dir()]) for root in roots
                ),
                missing_in_acc=len(ids - history),
                excluded_in_db=len(ids & excluded),
            )
        )
    counts = {}
    if repo.history.name == "accessions.tsv":
        from .registry import parse
        from collections import Counter

        records = parse(repo.history.read_bytes())
        counts = dict(Counter(row.status for row in records.values()))
    return dict(
        registry_counts=counts,
        genera=result,
        database_accessions=len(all_ids),
        history_accessions=len(history),
        missing_in_acc=sorted(all_ids - history),
        history_only=sorted(a for a, r in records.items() if r.status == "history_only")
        if counts
        else sorted(history - all_ids),
    )
