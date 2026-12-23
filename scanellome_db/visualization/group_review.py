from collections import defaultdict
from math import isfinite

from ..genus_overlay import species_totals


def _field(node, key):
    attrs = node.get("node_attrs") or {}
    value = attrs.get(key) if isinstance(attrs, dict) else None
    return value.get("value") if isinstance(value, dict) else value


def _edges(tree):
    leaves, spans, pending = [], {}, [(tree, None)]
    while pending:
        node, start = pending.pop()
        if not isinstance(node, dict):
            return [], {}, {}
        children = node.get("children") or []
        if not isinstance(children, list):
            return [], {}, {}
        if start is None:
            start = len(leaves)
            if children:
                pending.append((node, start))
                pending.extend((child, None) for child in reversed(children))
                continue
            leaves.append(node)
        spans[id(node)] = (node, start, len(leaves))

    # Each edge cuts the circular tip order at two boundaries, independent of rooting.
    edges, joints = {}, defaultdict(set)
    for node, start, end in spans.values():
        if end - start == len(leaves):
            continue
        edge = frozenset((start, end % len(leaves)))
        support = _field(node, "support")
        if type(support) in (int, float) and isfinite(support):
            edges[edge] = support
        else:
            edges.setdefault(edge, None)
        joints[edge].add(id(node))
    for node, _, _ in spans.values():
        children = node.get("children") or []
        if len(children) + (node is not tree) < 3:
            continue
        for child in children:
            _, start, end = spans[id(child)]
            joints[frozenset((start, end % len(leaves)))].add(id(node))
    return leaves, edges, joints


def review_groups(tree):
    """Report whole species nested inside a different group in an unrooted tree."""
    leaves, edges, joints = _edges(tree)
    labels, names, reps = [], set(), set()
    groups, species = defaultdict(int), defaultdict(list)
    for leaf in leaves:
        key = leaf.get("name")
        group, taxon = _field(leaf, "group"), _field(leaf, "species")
        if not all(isinstance(v, str) and v.strip() for v in (key, group, taxon)) or key in names:
            return []
        names.add(key)
        if _field(leaf, "representative") in (
            True, "Representative", "Published representative", "New candidate representative",
        ):
            reps.add(key)
        groups[group] += 1
        species[taxon].append(key)
        labels.append((group, taxon))
    known = {g for g in groups if g.casefold() not in {"na", "n/a"}}
    if len(known) < 3:
        return []

    # Adding or removing a taxon toggles its two boundaries in the group.
    bounds = defaultdict(set)
    owners = defaultdict(set)
    for i, current in enumerate(labels):
        owners[current[1]].add(current[0])
        for field, (before, after) in enumerate(zip(labels[i-1], current)):
            if before != after:
                bounds[field, before].add(i)
                bounds[field, after].add(i)
    candidates = {g: frozenset(bounds[0, g]) for g in known if len(bounds[0, g]) <= 4}
    results = []
    for taxon, tips in sorted(species_totals(species).items()):
        edge = frozenset(bounds[1, taxon])
        if len(owners[taxon]) != 1 or edge not in edges:
            continue
        group = next(iter(owners[taxon]))
        original = candidates.get(group)
        if not original or original in edges or (original ^ edge) not in edges:
            continue
        adjacent = {labels[j][0] for i in edge for j in (i-1, i)}
        for neighbour in sorted(adjacent - {group}):
            other = candidates.get(neighbour)
            if not other:
                continue
            union = other ^ edge
            if other in edges or union not in edges or joints[edge] & joints[union]:
                continue
            results.append(dict(species=taxon, group=group, neighbour=neighbour,
                                accessions=sorted(tips), representatives=sorted(reps.intersection(tips)),
                                support=edges[edge], surrounding=groups[neighbour]))
    return results
