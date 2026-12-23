"""Recheck direct NT links for one manually changed cluster."""

from fractions import Fraction
from functools import lru_cache

from .nt_direct import measure
from .nt_store import GroupStore


MINIMUM_PERCENT = 91


def covers(pair):
    matches, columns = pair
    return columns > 0 and 100 * matches >= MINIMUM_PERCENT * columns


def _choose_extra(uncovered, eligible, pair, lengths):
    """Prefer uncovered leaders that directly cover the most remaining members."""
    remaining = set(uncovered)
    chosen = []
    # A protected or non-promotable member can need another eligible member
    # that already has a link. Consider such bridges only if necessary.
    for candidates in (eligible & uncovered, eligible - uncovered):
        if not remaining:
            break
        neighbors = {leader: {k for k in remaining if covers(pair(k, leader))}
                     for leader in sorted(candidates)}
        while remaining:
            options = [r for r, links in neighbors.items() if links & remaining]
            if not options:
                break
            winner = min(options, key=lambda r: (r not in remaining, -len(neighbors[r] & remaining),
                                                 -lengths[r], r))
            chosen.append(winner)
            remaining.difference_update(neighbors.pop(winner))
    if remaining:
        raise ValueError("No eligible representative can cover these members at 91% NT without "
                         "reinstating the retired representative: " + ", ".join(sorted(remaining)[:10]))
    return chosen


def plan(root, genus, rows, members, cluster, new, existing, eligible):
    """Retain valid links to the requested replacement. Repair only uncovered links."""
    matrix = GroupStore(root, genus)
    ids = sorted(cluster)
    lengths = {k: len(rows[k][1]) for k in cluster}

    @lru_cache(maxsize=65536)
    def counts(a, b):
        if a == b:
            return lengths[a], lengths[a]
        return (matrix.lookup(a, b, members[a]["sequence_sha256"], members[b]["sequence_sha256"])
                or measure(rows[a][1], rows[b][1]))

    def pair(a, b):
        return counts(a, b) if a <= b else counts(b, a)

    def closest(key, panel):
        return min((rep for rep in panel if covers(pair(key, rep))),
                   key=lambda rep: (-Fraction(*pair(key, rep)), rep), default=None)

    direct = {key: pair(key, new) for key in ids}
    parents = {key: new for key in ids if covers(direct[key])}
    for key in sorted(set(ids) - parents.keys()):
        best = closest(key, existing)
        if best is not None:
            parents[key] = best

    uncovered = set(ids) - parents.keys()
    extra = _choose_extra(uncovered, eligible, pair, lengths)
    parents.update({rep: rep for rep in extra})
    for key in sorted(uncovered - parents.keys()):
        parents[key] = closest(key, extra)
    assignments = {}
    for key in ids:
        parent = parents[key]
        if parent is None or not covers(pair(key, parent)):
            raise ValueError("No verified direct NT link for " + key)
        m, n = pair(key, parent)
        assignments[key] = dict(representative=parent, matches=m, columns=n)
    return dict(minimum_nt_percent=MINIMUM_PERCENT, additional_representatives=extra,
                direct_nt_coverage={k: dict(matches=m, columns=n) for k, (m, n) in direct.items()},
                assignments=assignments)
