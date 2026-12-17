"""Offline migration check. No database writes, downloads or publication."""

import argparse
from pathlib import Path

from .config import GENERA, SMALL, GROUPS
from .core import accession, inventory, read_fasta, write_tsv
from .metadata import previous
from .policy import CurationPolicy
from .repository import Repository
from .representatives import build_representatives


def run_trial(repo, out, baseline, version, sample):
    output = repo.output(out)
    if sample < 1:
        raise ValueError("Sample size must be positive")
    by_genus, _, _, blocked = inventory(repo.src)
    blocked.update(CurationPolicy.load(repo.curation).rules)
    results = []
    for genus in [GENERA["gamma"], GENERA["beta"], GENERA["alpha"], *SMALL]:
        old = previous(repo, genus, baseline)
        data = old.read_bytes()
        ids = None
        if genus in GROUPS:
            prior = {accession(h) for h, _ in read_fasta(old)}
            ids = sorted(by_genus[genus] - prior - blocked)[:sample]
        dest = output / genus
        result = build_representatives(
            repo,
            genus,
            dest,
            release=version,
            previous_fasta=old,
            accessions=ids,
            preview=True,
        )
        final = (dest / "representatives.preview.fasta").read_bytes()
        if old.read_bytes() != data or not final.startswith(data):
            raise ValueError("Historical records changed for " + genus)
        result["scope"] = "sample" if ids is not None else "full"
        results.append(result)
    write_tsv(
        output / "summary.tsv", list(results[0]), [list(r.values()) for r in results]
    )
    print("Test complete - see " + str(output / "summary.tsv"))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, default=Path.cwd())
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--previous", default="2025.3")
    p.add_argument("--version", default="2026.1")
    p.add_argument(
        "--sample",
        type=int,
        default=2,
        help="Maximum non-representative records per large genus",
    )
    args = p.parse_args()
    run_trial(Repository(args.repo), args.out, args.previous, args.version, args.sample)
