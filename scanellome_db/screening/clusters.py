"""Compare direct member-to-representative links within one candidate group.

An estimate is read-only. A run retains every current representative, including
exemplars. Scores use align.METHOD, independently of CD-HIT or historical
coverage. No output from this experiment is a candidate or a release file.
"""
import argparse
import csv
from dataclasses import dataclass
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from .. import align
from ..candidate_state import json_bytes, load_candidate, sha
from ..config import GENERA, GROUPS, select_genera
from ..core import accession, records, write_tsv
from ..metadata import ALPHA_GROUPS, fields
from .identity import IdentityMatrix


@dataclass(frozen=True)
class Member:
    species: str
    sequence: str
    representative: str


def _read_group(bundle, group, scope):
    files, state = bundle["files"], bundle["state"]
    genus = state["genus"]
    if "tree_snapshot.json" not in files or not re.fullmatch("[A-Z]", group):
        raise ValueError("Expected a named group in a candidate tree snapshot")
    label = ALPHA_GROUPS.get(group) if genus == GENERA["alpha"] else group

    def selected(name):
        for header, sequence in records(files[name].decode("ascii")):
            tags = fields(header)
            if tags["GENUS"] != genus:
                raise ValueError("Mismatched candidate genus")
            if tags["GROUP"] == label:
                yield accession(header), tags["SPECIES"], sequence

    reps = {key for key, _, _ in selected("representatives.fasta")}
    members = json.loads(files["members.json"])
    result = {}
    for key, species, sequence in selected("all_sequences.fasta"):
        if scope == "representatives" and key not in reps:
            continue
        row = members.get(key, {})
        if (row.get("status") != "eligible"
                or row.get("sequence_sha256") != sha(sequence.encode())
                or species.lower() in {"n/a", "na", "unknown", "unclassified"}):
            raise ValueError("Inconsistent candidate metadata for " + key)
        result[key] = Member(species, sequence, row.get("representative"))
    if not result:
        raise ValueError("No candidate records for group " + group)
    if not reps <= result.keys():
        raise ValueError("Missing representative in group snapshot: " + ", ".join(sorted(reps - result.keys())))
    if scope == "all":
        for key, row in members.items():
            if (row.get("status") == "eligible" and row.get("representative") in reps
                    and key not in result):
                raise ValueError("Missing eligible member from group snapshot: " + key)
    for key, row in result.items():
        rep = row.representative
        if (rep not in reps or (key in reps and rep != key)
                or row.species != result[rep].species):
            raise ValueError("Invalid current representative link for " + key)
    return result


def _cover(graph, representatives):
    """Cover remaining members directly, with reproducible accession tie breaks."""
    centers = set(representatives)
    pending = set(graph)
    for rep in centers:
        pending.difference_update(graph[rep])
    while pending:
        leader = min(pending, key=lambda k: (-len(graph[k].keys() & pending), k))
        centers.add(leader)
        pending.difference_update(graph[leader])
    return centers


def _pct(value):
    return f"{float(value):.6f}"


def _evaluate(rows, cutoff, matrix, out):
    reps = {item.representative for item in rows.values()}
    graph = {key: {key: Fraction(100)} for key in rows}
    previous = {rep: Fraction(100) for rep in reps}
    conflicts = overlaps = 0
    with (gzip.open(out / "pairs.tsv.gz", "wt", newline="", encoding="utf-8") as pairs,
          (out / "conflicts.tsv").open("w", newline="", encoding="utf-8") as issues):
        scores = csv.writer(pairs, delimiter="\t", lineterminator="\n")
        scores.writerow(["first", "second", "matches", "denominator", "identity_pct"])
        audit = csv.writer(issues, delimiter="\t", lineterminator="\n")
        audit.writerow(["reason", "first", "species_first", "second", "species_second", "identity_pct"])
        for index, (a, b) in enumerate(combinations(sorted(rows), 2), 1):
            left, right = rows[a], rows[b]
            score, matches, length = matrix.compare(left.sequence, right.sequence)
            if index % 512 == 0:
                matrix.checkpoint()
            scores.writerow([a, b, matches, length, _pct(score)])
            if left.representative == b:
                previous[a] = score
            if right.representative == a:
                previous[b] = score
            if score < cutoff:
                continue
            if left.species != right.species:
                conflicts += 1
                audit.writerow(["different_species", a, left.species, b, right.species, _pct(score)])
                continue
            if a in reps and b in reps:
                overlaps += 1
                audit.writerow(["protected_overlap", a, left.species, b, right.species, _pct(score)])
            graph[a][b] = graph[b][a] = score

    centers = _cover(graph, reps)
    assignments = []
    changed = 0
    for key in sorted(rows):
        row = rows[key]
        old = row.representative
        links = graph[key]
        choice = key if key in centers else min(
            links.keys() & centers, key=lambda rep: (-links[rep], rep != old, rep)
        )
        changed += int(old != choice)
        assignments.append([
            key, row.species, sha(row.sequence.encode()), old, _pct(previous[key]),
            previous[key] >= cutoff, choice, _pct(links[choice]), old != choice,
        ])
    write_tsv(out / "assignments.tsv", [
        "accession", "species", "sequence_sha256", "current", "current_pct",
        "current_covered", "proposed", "proposed_pct", "changed",
    ], assignments)
    return dict(
        current_direct=sum(v >= cutoff for v in previous.values()),
        proposed_direct=len(assignments), changed_links=changed,
        added_representatives=sorted(centers - reps), protected_overlaps=overlaps,
        cross_species_pairs=conflicts, cache_hits=matrix.hits, cache_writes=matrix.misses,
    )


def _run(args):
    root = args.repo.resolve()
    genera = select_genera([args.genus])
    if len(genera) != 1 or genera[0] not in GROUPS:
        raise ValueError("Choose one of alpha, beta, gamma")
    genus, group = genera[0], args.group.upper()
    bundle = load_candidate(root, genus)
    if not bundle:
        raise ValueError("Missing snapshot for " + genus)
    rows = _read_group(bundle, group, args.scope)
    count = len(rows)
    pairs = count * (count - 1) // 2
    summary = dict(
        genus=genus, group=group, scope=args.scope, records=count, pairs=pairs,
        representatives=len({item.representative for item in rows.values()}),
        generation=bundle["state"]["generation"], state_sha256=bundle["state_sha256"],
        estimate_only=not args.run,
    )
    if not args.run:
        return summary
    if not args.identity or not re.fullmatch(r"[0-9]{1,3}(?:\.[0-9]{1,6})?", args.identity):
        raise ValueError("--run requires --identity as an explicit percentage")
    cutoff = Fraction(args.identity)
    if not 0 < cutoff <= 100:
        raise ValueError("Identity must be greater than 0 and at most 100 percent")
    if pairs > args.max_pairs:
        raise ValueError(f"{pairs} pairs exceed the budget. Set --max-pairs {pairs} or use a smaller scope")
    for key, row in rows.items():
        try:
            align.coding_translation(row.sequence)
        except ValueError as exc:
            raise ValueError(f"{key}: {exc}") from exc

    work = root / "work" / "2026.2" / "clusters"
    cache = work / "identity.sqlite3"
    if cache.resolve() != cache or cache.is_symlink():
        raise ValueError("Unexpected symbolic link in experiment path")
    work.mkdir(parents=True, exist_ok=True)
    summary.update(minimum_percent=args.identity, method=align.METHOD)
    with TemporaryDirectory(dir=work, prefix=".staging-") as temp:
        stage = Path(temp)
        with IdentityMatrix(cache) as matrix:
            summary.update(_evaluate(rows, cutoff, matrix, stage))
        target = work / f"{genus}-{group}-{args.scope}-{stage.name.removeprefix('.staging-')}"
        (stage / "summary.json").write_bytes(json_bytes(summary))
        stage.rename(target)
    return dict(summary, output=str(target))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    parser.add_argument("--genus", required=True, help="alpha, beta or gamma")
    parser.add_argument("--group", required=True, help="Tree group letter, e.g. G or K")
    parser.add_argument("--scope", choices=("all", "representatives"), default="all")
    parser.add_argument("--run", action="store_true", help="Compute and save a local comparison")
    parser.add_argument("--identity", help="Inclusive nucleotide identity in percent (required for --run)")
    parser.add_argument("--max-pairs", type=int, default=10000, help="Hard limit on distinct row pairs")
    args = parser.parse_args(argv)
    try:
        result = _run(args)
    except (OSError, RuntimeError, ValueError, sqlite3.Error) as exc:
        parser.error(str(exc))
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
