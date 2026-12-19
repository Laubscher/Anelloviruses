"""Read-only ORF1 end screening before representative clustering."""
from array import array
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import csv
import re
from statistics import median

from .align import prepare_sequence
from .core import InvalidORF1, write_tsv
from .metadata import fields

K = 11
MAX_PEERS = 5
MIN_SUPPORT = 3
MIN_DIVERGENCE = 15
END_OFFSET = 30
RULESET = "terminal-qc-v3"


@dataclass(frozen=True)
class Pair:
    peer: str
    start_offset: int
    tail: int
    peer_tail: int
    events: tuple = ()


def _words(seq, step):
    return {seq[i:i+K] for i in range(0, len(seq)-K+1, step)}


def _neighbors(queries, refs, dna):
    """Rank distinct eligible ORFs within this species. Ties use accession order."""
    import numpy as np

    if not refs:
        for a in queries:
            yield a, []
        return
    centre = median(len(dna[b]) for b in refs)
    unique = {}
    for b in sorted(refs):
        if 0.90 * centre <= len(dna[b]) <= 1.10 * centre:
            unique.setdefault(dna[b], b)
    peers = list(unique.values())
    postings = defaultdict(lambda: array("I"))
    for i, b in enumerate(peers):
        for word in _words(dna[b], 1):
            postings[word].append(i)
    for a in queries:
        data = b"".join(postings[w] for w in _words(dna[a], 2) if w in postings)
        counts = np.bincount(np.frombuffer(data, dtype=np.uintc), minlength=len(peers))
        best = []
        for i in np.argsort(-counts, kind="stable"):
            if not counts[i]:
                break
            b = peers[i]
            if dna[b] != dna[a]:
                best.append(b)
                if len(best) == MAX_PEERS:
                    break
        yield a, best


def _sw(lib, a, b, opening, matrix):
    res = lib.sw_trace_striped_16(a, b, opening, 1, matrix)
    if res.saturated:
        res = lib.sw_trace_scan_32(a, b, opening, 1, matrix)
    if res.saturated:
        raise ValueError("Saturated local alignment")
    return res


def _events(res, length):
    """Non-triplet gaps in the last fifth of the aligned reference ORF."""
    tr = res.traceback
    q, r = tr.query, tr.ref
    start = res.end_query + 1 - len(q.replace("-", ""))
    other = res.end_ref + 1 - len(r.replace("-", ""))
    events = []
    for sign, text in [(-1, q), (1, r)]:
        for gap in re.finditer("-+", text):
            i = gap.start()
            pos = start + i - q.count("-", 0, i) + 1
            ref_pos = other + i - r.count("-", 0, i) + 1
            if len(gap[0]) % 3 and ref_pos * 5 > length * 4:
                events.append((pos, sign * len(gap[0])))
    return tuple(sorted(events))


def _compare(a, b, dna, protein, lib, matrix):
    aa, bb = protein[a], protein[b]
    hit = _sw(lib, aa, bb, 11, lib.blosum62)
    if hit.score <= 0:
        return None
    tr = hit.traceback
    # A short local match is not evidence for missing ends.
    aligned = min(len(x.replace("-", "")) for x in (tr.query, tr.ref))
    if aligned < 0.7 * min(len(aa), len(bb)):
        return None
    left = hit.end_query + 1 - len(tr.query.replace("-", ""))
    other = hit.end_ref + 1 - len(tr.ref.replace("-", ""))
    tail = len(aa) - hit.end_query - 1
    peer_tail = len(bb) - hit.end_ref - 1
    events = ()
    if min(tail, peer_tail) >= MIN_DIVERGENCE:
        nt = _sw(lib, dna[a], dna[b], 9, matrix)
        if nt.score > 0:
            events = _events(nt, len(dna[b]))
    return Pair(b, other-left, tail, peer_tail, events)


def classify(pairs):
    """Heuristic flags only. One vote per independent comparison."""
    required = max(MIN_SUPPORT, len(pairs)//2 + 1)
    if len(pairs) < required:
        return "insufficient_peers", 0, ""
    votes = Counter(event for p in pairs for event in set(p.events)
                    if min(p.tail, p.peer_tail) >= MIN_DIVERGENCE)
    if votes:
        event = min(votes, key=lambda e: (-votes[e], e))
        if votes[event] >= required:
            return "possible_frameshift", votes[event], f"{event[0]}:{event[1]:+d}"
    for label, test in (
        ("long_c_terminus", lambda p: p.tail - p.peer_tail >= END_OFFSET),
        ("short_c_terminus", lambda p: p.peer_tail - p.tail >= END_OFFSET),
        ("short_n_terminus", lambda p: p.start_offset >= END_OFFSET),
        ("long_n_terminus", lambda p: p.start_offset <= -END_OFFSET),
    ):
        count = sum(test(p) for p in pairs)
        if count >= required:
            return label, count, ""
    return "no_signal", 0, ""


def screen(stage, current, protected, excluded, candidates, threads, targets=None):
    """Keep eligible peers available even when only new queries need review."""
    try:
        import parasail
    except ImportError as exc:
        raise RuntimeError("Pre-cluster QC requires the representatives extra (parasail)") from exc
    if threads < 1:
        raise ValueError("Expected a positive thread count")
    matrix = parasail.matrix_create("ACGTN", 2, -2)
    records = dict(current)
    # Track an historical variant separately even when its accession also occurs in ALL.
    for a, record in protected.items():
        if a not in current:
            records[a] = record
        elif current[a] != record:
            records[a + "@previous"] = record
    dna = {a: s for a, (_, s) in records.items()}
    species = {a: fields(h)["SPECIES"] for a, (h, _) in records.items()}
    needed = {species[a] for a in targets if a in species} if targets is not None else None
    protein, invalid = {}, {}
    refs, queries = defaultdict(list), defaultdict(list)
    for a, seq in dna.items():
        query = targets is None or a in targets
        if not query and (species[a] not in needed or a not in current or a in excluded):
            continue
        try:
            tr = prepare_sequence(seq)
        except InvalidORF1 as exc:
            if query:
                invalid[a] = str(exc)
            continue
        protein[a] = tr.protein
        if query:
            queries[species[a]].append(a)
        if a in current and a not in excluded and not tr.possible_stops:
            refs[species[a]].append(a)
    rows, details = [], []
    columns = ["accession", "source", "species", "nt", "status", "support", "comparisons",
               "indel_position_and_delta_nt", "median_unaligned_aa", "median_end_offset_aa",
               "peers", "note"]
    def record(key, pairs, label, support=0, event="", note=""):
        a = key.partition("@")[0]
        role = ("previous" if key != a or a not in current else
                "candidate" if a in candidates else
                "protected" if a in protected and protected[a] == current[a] else "all")
        rows.append([a, role, species[key], len(dna[key]), label, support, len(pairs), event,
                     median(p.tail for p in pairs) if pairs else "",
                     median(p.tail-p.peer_tail for p in pairs) if pairs else "",
                     ",".join(p.peer for p in pairs), note])
        for p in pairs:
            details.append([a, role, p.peer, p.start_offset, p.tail, p.peer_tail,
                            ",".join(f"{pos}:{size:+d}" for pos, size in p.events)])
    for a, reason in invalid.items():
        record(a, [], "invalid_orf", note=reason)

    def compare(item):
        a, peers = item
        pairs = [_compare(a, b, dna, protein, parasail, matrix) for b in peers]
        return a, [p for p in pairs if p is not None]

    checked = len(invalid) + sum(map(len, queries.values()))
    print(f"Pre-cluster QC: screening {checked} records", flush=True)
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for sp in sorted(queries):
            jobs = _neighbors(sorted(queries[sp]), refs[sp], dna)
            for a, pairs in pool.map(compare, jobs):
                record(a, pairs, *classify(pairs))
    flags = [r for r in rows if r[4] not in {"no_signal", "insufficient_peers"}]
    terminal = [r for r in flags if r[4] == "possible_frameshift" or r[4].endswith("_terminus")]
    write_tsv(stage / "precluster_terminal.tsv", columns, sorted(terminal))
    write_tsv(stage / "precluster_qc.tsv", columns, sorted(rows))
    write_tsv(stage / "precluster_review.tsv", columns, sorted(flags))
    write_tsv(stage / "precluster_pairs.tsv",
              ["accession","source","reference","start_offset_aa","unaligned_aa",
               "reference_unaligned_aa","indels_position_and_delta_nt"], sorted(details))
    summary = dict(rules=RULESET, records=len(rows), comparisons=len(details),
                   alerts=len(flags), terminal_alerts=len(terminal), counts=dict(sorted(Counter(r[4] for r in rows).items())))
    print(f"Pre-cluster QC: {len(flags)} alerts, including {len(terminal)} terminal flags. "
          "No automatic exclusions.", flush=True)
    return summary

def selected_alerts(stage, exported, current):
    """Restrict the existing QC report to the exact exported representatives."""
    with (stage / "precluster_review.tsv").open(newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows)
        selected = []
        for row in rows:
            acc, source = row[:2]
            if acc not in exported:
                continue
            uses_previous = exported[acc] != current.get(acc)
            if (source == "previous") == uses_previous:
                selected.append(row)
    write_tsv(stage / "representatives_review.tsv", header, selected)
    if selected:
        print("Representatives to review: " + ", ".join(r[0] for r in selected[:12])
              + (" ..." if len(selected) > 12 else ""), flush=True)
    return len(selected)
