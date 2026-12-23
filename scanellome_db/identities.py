"""Inspect measured candidate identity pairs locally, without running any comparisons."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from . import align, identity_store
from .config import GENERA, select_genera
from .core import digest
from .metadata import ALPHA_GROUPS

PREVIEW = 5


def _accession(value):
    # Keep local IDs intact. Only strip a GenBank accession.version suffix.
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value):
        raise ValueError("Invalid accession " + value)
    match = re.fullmatch(r"([A-Za-z]{1,6}_?[0-9]{5,})(?:\.[1-9][0-9]*)?", value)
    return match[1].upper() if match else value


def _filters(args, genus):
    keys = tuple(_accession(value) for value in args.accession)
    if len(keys) > 2 or len(keys) != len(set(keys)):
        raise ValueError("Use --accession once or twice with distinct accessions")
    if args.group == "" or args.species == "":
        raise ValueError("A group or species filter cannot be empty")
    groups = {args.group}
    if args.group and genus == GENERA["alpha"]:
        groups.add(ALPHA_GROUPS.get(args.group.upper(), args.group))

    def matches(row):
        a, b, ga, gb, sa, sb = row[:6]
        return ((not keys or all(key in (a, b) for key in keys))
                and (not args.group or (ga in groups and gb in groups))
                and (not args.species or sa == sb == args.species))

    return matches


def _freshness(repo, genus, index, allow_stale):
    state = repo / "candidates" / genus / "state.json"
    reasons = []
    if any(path.is_symlink() for path in (state, state.parent, state.parent.parent)) or not state.is_file():
        reasons.append("missing or unsafe candidate state")
    elif digest(state) != index["state_sha256"]:
        reasons.append("candidate state changed")
    if index["method"] != align.METHOD:
        reasons.append("identity method changed")
    if reasons and not allow_stale:
        raise ValueError("Stale identity index (" + ", ".join(reasons) + "). Use --allow-stale to inspect it.")
    return reasons


def _summary(repo, genus, index, matches, writer=None):
    """Stream the full index for integrity checks, retaining only a small preview."""
    counts, preview = Counter(), []
    smallest = largest = None
    seen = selected = 0
    mean = 0.0
    if writer is not None:
        writer.writerow(identity_store.COLUMNS)
    for row in identity_store.iter_rows(repo, genus, index):
        seen += 1
        if not matches(row):
            continue
        if writer is not None:
            writer.writerow(row)
        numerator, denominator = int(row[8]), int(row[9])
        if denominator <= 0 or not 0 <= numerator <= denominator:
            raise ValueError("Invalid identity counts")
        selected += 1
        counts[row[-1]] += 1
        score = 100 * numerator / denominator
        mean += (score - mean) / selected
        if smallest is None or score < smallest[0]:
            smallest = score, numerator, denominator
        if largest is None or score > largest[0]:
            largest = score, numerator, denominator
        if len(preview) < PREVIEW:
            preview.append(f"{row[0]}  {row[1]}  {score:.6f}%  {numerator}/{denominator}  {row[-1]}")
    if seen != index["pair_count"]:
        raise ValueError("Identity index pair count mismatch")
    lines = [f"Measured pairs matching filters: {selected} of {seen} stored",
             f"verified={counts['verified']}  incomplete_panel={counts['incomplete_panel']}"]
    if not selected:
        return lines + ["No matching measurement. Identity is unavailable."]
    for label, (score, numerator, denominator) in (("Minimum", smallest), ("Maximum", largest)):
        lines.append(f"{label}: {score:.6f}% ({numerator}/{denominator})")
    lines.append(f"Unweighted mean: {mean:.6f}% across {selected} measured pairs")
    lines.append(f"Showing {len(preview)} of {selected} (accessions, identity, matches/denominator, status)")
    return lines + preview


def _output(repo, path):
    target = path.absolute()
    if target.exists() or target.is_symlink():
        raise ValueError("Output already exists: " + str(target))
    if any(p.is_symlink() for p in target.parents):
        raise ValueError("Output cannot have symlink ancestors")
    target = target.resolve()
    protected = ("src", "FASTA", "CSV", "candidates", "config", ".git", ".github", "identities", "identities_nt",
                 "scanellome_db", "tests", "archive")
    if target == repo or any(target.is_relative_to(repo / name) for name in protected):
        raise ValueError("Choose an output directory outside the repository data directories")
    target.parent.mkdir(parents=True, exist_ok=True)
    return target


def _run(args):
    genera = select_genera([args.genus], include_unclassified=False)
    if len(genera) != 1:
        raise ValueError("Select one named genus")
    genus, repo = genera[0], args.repo.resolve(strict=True)
    matches = _filters(args, genus)
    index = identity_store.read_index(repo, genus)
    stale = _freshness(repo, genus, index, args.allow_stale)
    if stale:
        print("Warning: stale identity index (" + ", ".join(stale) + ")", file=sys.stderr)

    def recheck():
        if _freshness(repo, genus, index, True) != stale:
            raise ValueError("Candidate state or identity method changed during inspection. Retry.")

    if args.out is None:
        lines = _summary(repo, genus, index, matches)
        recheck()
    else:
        from .identity_view import write_view
        target = _output(repo, args.out)
        with TemporaryDirectory(prefix=".identity-export-", dir=target.parent) as tmp:
            stage = Path(tmp)
            pairs = stage / "pairs.tsv"
            with pairs.open("x", encoding="utf-8", newline="") as stream:
                lines = _summary(repo, genus, index, matches,
                                 csv.writer(stream, delimiter="\t", lineterminator="\n"))
            write_view(stage / "index.html", pairs, genus=genus, version=index["target_version"],
                       method=index["method"], state_sha256=index["state_sha256"], stale=bool(stale))
            recheck()
            if target.exists() or target.is_symlink():
                raise ValueError("Output already exists: " + str(target))
            stage.rename(target)
        lines.append(f"Exported {target / 'pairs.tsv'} and {target / 'index.html'}")
    print(f"{genus} {index['target_version']} ({'stale' if stale else 'current'})")
    print(f"State SHA-256: {index['state_sha256']}")
    print(f"Method SHA-256: {index['method_sha256']}")
    print(*lines, sep="\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--genus", required=True, help="One candidate genus or alias, e.g. beta")
    parser.add_argument("--accession", action="append", default=[],
                        help="Match either end of a pair. Repeat once to select one unordered pair.")
    parser.add_argument("--species", help="Exact species label required at both ends")
    parser.add_argument("--group", help="Group at both ends (Alpha letters also accepted)")
    parser.add_argument("--allow-stale", action="store_true", help="Inspect an outdated snapshot explicitly")
    parser.add_argument("--out", type=Path, help="New directory for filtered pairs.tsv and index.html")
    try:
        _run(parser.parse_args(argv))
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
