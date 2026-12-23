"""Group diagnostics and branch supports independent of display rooting."""

from io import StringIO
from math import isfinite
import re

from Bio import Phylo
from Bio.Phylo.NewickIO import NewickError


_PAIR = re.compile(r"(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?)")


def _support(node, fasttree):
    if node.name is None and node.confidence is None:
        return None
    if fasttree:
        if node.name is not None or node.confidence is None or not 0 <= node.confidence <= 1:
            raise ValueError("Expected FastTree SH-like support from 0 to 1")
        return (float(node.confidence),)
    match = _PAIR.fullmatch(node.name or "")
    if not match:
        raise ValueError("Expected SH-aLRT/UFBoot support percentages")
    pair = tuple(map(float, match.groups()))
    if not all(0 <= x <= 100 for x in pair):
        raise ValueError("IQ-TREE support outside 0 to 100")
    return pair


def _key(side, universe):
    # Always store the side excluding the first accession, even after rerooting.
    return universe ^ side if side & 1 else side


def _walk(root, bits, universe, *, display):
    """Postorder traversal with one integer bit per tip. No recursion depth limit."""
    seen, masks = set(), {}
    leaves = 0
    pending = [(root, False)]
    while pending:
        node, closing = pending.pop()
        if display:
            if not isinstance(node, dict) or not isinstance(node.get("node_attrs", {}), dict):
                raise ValueError("Invalid display node")
            children, name = node.get("children", []), node.get("name")
            if not isinstance(children, list):
                raise ValueError("Invalid display children")
        else:
            children, name = node.clades, node.name
            length = node.branch_length
            if length is not None and (not isfinite(length) or length < 0):
                raise ValueError("Invalid Newick branch length")
            if len(children) == 1:
                raise ValueError("Unexpected unary branch in Newick")
        if closing:
            side = 0
            for child in children:
                side |= masks.pop(id(child))
        else:
            if id(node) in seen:
                raise ValueError("Repeated tree node")
            seen.add(id(node))
            if children:
                pending.append((node, True))
                pending.extend((child, False) for child in children)
                continue
            if not isinstance(name, str) or name not in bits or leaves & bits[name]:
                raise ValueError("Unknown or duplicate tip")
            side = bits[name]
            leaves |= side
        masks[id(node)] = side
        # Only internal edges with at least two tips on each side are informative.
        if children and node is not root and 1 < side.bit_count() < len(bits) - 1:
            yield node, _key(side, universe)
        else:
            yield node, None
    if leaves != universe:
        raise ValueError("Missing tips in tree")


def _branches(newick, bits, universe, fasttree):
    if not isinstance(newick, str) or not newick.rstrip().endswith(";"):
        raise ValueError("Expected a complete Newick tree")
    try:
        root = Phylo.read(StringIO(newick), "newick").root
    except (NewickError, ValueError, IndexError) as error:
        raise ValueError("Invalid Newick tree") from error
    branches = {}
    for node, edge in _walk(root, bits, universe, display=False):
        values = _support(node, fasttree) if node.clades else None
        if edge is None:
            continue
        previous = branches.get(edge)
        if previous is not None and values is not None and previous != values:
            raise ValueError("Conflicting support for one unrooted split")
        branches[edge] = previous or values
    return branches


def _decision(group, universe, branches):
    if group.bit_count() < 2 or (universe ^ group).bit_count() < 2:
        return None, None, None
    key = _key(group, universe)
    if key in branches:
        return True, branches[key], None

    strongest = None
    outcome = None
    for side, support in branches.items():
        overlap = group & side
        # Incompatible splits have a tip in each of the four intersections.
        if overlap and overlap != group and overlap != side and (group | side) != universe:
            outcome = False
            if support and (not strongest or support[::-1] > strongest[::-1]):
                strongest = support
    return outcome, None, strongest


def annotate(newick: str, labels: dict[str, str], display: dict | None = None,
             *, fasttree=False) -> list[dict]:
    """Check named groups and copy support to the same edges of an Auspice tree.

    None denotes an uninformative or unresolved split. A conflicting split can
    be observed even if the edge has no support value.
    """
    if not isinstance(labels, dict) or not labels or any(
        not isinstance(x, str) or not x.strip() for item in labels.items() for x in item
    ):
        raise ValueError("Expected nonempty tip and group names")
    bits = {name: 1 << i for i, name in enumerate(labels)}
    universe = (1 << len(bits)) - 1
    fields = ("sh_like",) if fasttree else ("sh_alrt", "ufboot")
    branches = _branches(newick, bits, universe, fasttree)
    if display is not None:
        nodes = list(_walk(display, bits, universe, display=True))
        if {edge for _, edge in nodes if edge is not None} != branches.keys():
            raise ValueError("Display and Newick topologies differ")
        for node, edge in nodes:
            attrs = node.get("node_attrs", {})
            attrs.pop("sh_like", None)
            attrs.pop("sh_alrt", None)
            attrs.pop("ufboot", None)
            support = branches.get(edge)
            if support:
                attrs = node.setdefault("node_attrs", {})
                for field, value in zip(fields, support):
                    attrs[field] = {"value": value}

    groups = {}
    for name, group in labels.items():
        if group.casefold() not in {"na", "n/a"}:
            groups[group] = groups.get(group, 0) | bits[name]
    rows = []
    for name, mask in sorted(groups.items()):
        outcome, direct, conflict = _decision(mask, universe, branches)
        row = dict(group=name, tips=mask.bit_count(), monophyletic=outcome)
        for i, field in enumerate(fields):
            row[field] = direct[i] if direct else None
            row["conflicting_" + field] = conflict[i] if conflict else None
        rows.append(row)
    return rows
