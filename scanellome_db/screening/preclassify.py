"""Rank candidate groups from a saved nucleotide IQ-TREE analysis, offline.

Example: python3 -m scanellome_db.screening.preclassify --genus beta
--tree results.json --scope representatives --out work/beta-order.tsv

Each labelled tip is evaluated without its own label. Unlabelled tips can
receive an order too. Nothing is placed, assigned or written to the database.
"""

import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
from pathlib import Path
import re
import time

from ..config import GENERA, GROUPS, genus_directories, select_genera
from ..core import accession, read_fasta
from ..metadata import ALPHA_GROUPS, fields
from ..visualization.collect import canonical_fasta
from .phylogeny import GroupOrder, NucleotideGuide


def _fasta(path, genus):
    rows = {}
    seen = set()
    for header, seq in read_fasta(path):
        key = header.split(",")[0]
        base = accession(header)
        tags = fields(header, strict=False)
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", key) or base in seen:
            raise ValueError("Invalid or duplicate FASTA accession - " + key)
        if tags.get("GENUS", genus) != genus:
            raise ValueError("Mixed genera in FASTA - " + key)
        rows[key] = (seq, tags)
        seen.add(base)
    return rows


def _labels(genus, rows):
    alpha = {v: k for k, v in ALPHA_GROUPS.items()}
    labels = {}
    for tip, (_, tags) in rows.items():
        label = tags.get("GROUP", "n/a")
        if label in {"NA", "n/a"}:
            continue
        if genus == GENERA["alpha"]:
            label = alpha.get(label, "")
        if not re.fullmatch("[A-Z]+", label):
            raise ValueError("Invalid group for " + tip)
        labels[tip] = label
    return labels


def _result(path, genus, scope, snapshot):
    try:
        saved = json.loads(path.read_bytes())
    except FileNotFoundError:
        return {}, "missing_tree"
    except (ValueError, RecursionError):
        return {}, "invalid_tree"
    if not isinstance(saved, dict):
        return {}, "invalid_tree"
    if "results" in saved:
        entries = saved["results"]
        if not isinstance(entries, list) or not all(isinstance(x, dict) for x in entries):
            return {}, "invalid_tree"
        selected = [x for x in entries if x.get("scope") == scope and x.get("molecule") == "nt"]
        if len(selected) != 1:
            return {}, "ambiguous_tree" if selected else "missing_tree"
        result = selected[0]
        if result.get("state_sha256") != saved.get("state_sha256"):
            return {}, "stale_tree"
    else:
        result = saved
    if result.get("molecule") != "nt":
        return {}, "not_nucleotide"
    if result.get("genus", genus) != genus or result.get("scope", scope) != scope:
        return {}, "stale_tree"
    if snapshot is not None:
        expected = snapshot.provenance(scope, "nt")
        if any(result.get(k) != v for k, v in expected.items()):
            return {}, "stale_tree"
    return result, ""


def evaluate(args):
    names = select_genera([args.genus])
    if len(names) != 1 or names[0] not in GROUPS:
        raise ValueError("Select alpha, beta or gamma")
    genus = names[0]
    snapshot = None
    if args.fasta:
        rows = _fasta(args.fasta, genus)
        roots = set()
    else:
        from ..iq_candidate import Snapshot

        snapshot = Snapshot.read(args.repo, genus)
        rows = snapshot.subset(args.scope)
        roots = {p.name.rsplit("-", 1)[-1] for p in genus_directories(args.repo / "src", genus)}
    labels = _labels(genus, rows)
    groups = tuple(sorted((roots | set(labels.values())) - {"NA"}))
    if not groups or not labels:
        raise ValueError("At least one labelled reference is required")
    extra = ("NA",) if "NA" in roots or len(labels) < len(rows) else ()
    queries = args.query or sorted(rows)
    if len(set(queries)) != len(queries) or any(
        not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", key) for key in queries
    ):
        raise ValueError("Expected distinct, exact tree tip names for --query")

    sequences = {k: seq for k, (seq, _) in rows.items()}
    result, fallback = _result(args.tree, genus, args.scope, snapshot)
    guide = NucleotideGuide(result, sequences)
    counts = Counter()
    correct = tested = 0
    output = []
    start = time.monotonic()
    for query in queries:
        order = (GroupOrder(groups, fallback) if fallback else guide.order(query, groups, labels))
        if order.reason == "patristic_distance" and len(groups) < 2:
            order = GroupOrder(groups, "single_group")
        expected = labels.get(query, "")
        first = order.groups[0] if order.reason == "patristic_distance" else ""
        if expected and first:
            tested += 1
            correct += first == expected
        counts[order.reason] += 1
        output.append((query, expected, first, ",".join(order.groups + extra), order.reason))
    elapsed = time.monotonic() - start
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("accession", "known_group", "first_group", "search_order", "reason"))
        writer.writerows(output)
    return dict(genus=genus, scope=args.scope, queries=len(queries), reasons=dict(counts),
                guided_labelled=tested, correct_first=correct, ordering_seconds=round(elapsed, 4),
                input_sha256=sha256(canonical_fasta(sequences)).hexdigest(),
                tree_sha256=result.get("tree_sha256") if counts["patristic_distance"] else None)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genus", required=True)
    parser.add_argument("--scope", choices=("representatives", "all"), default="representatives")
    parser.add_argument("--tree", type=Path, required=True,
                        help="iq_candidate NT JSON or candidate IQ-TREE results.json archive")
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--fasta", type=Path, help="Exact tagged tree input instead of a candidate")
    parser.add_argument("--query", action="append", help="Exact tip, repeatable. Default is all tips")
    parser.add_argument("--out", type=Path, required=True, help="New TSV file")
    args = parser.parse_args(argv)
    try:
        print(json.dumps(evaluate(args), sort_keys=True))
    except (OSError, ValueError, ImportError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
