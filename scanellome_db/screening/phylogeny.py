"""Explore group order on a local nucleotide IQ-TREE result.

Construct one NucleotideGuide per input snapshot. The result is the dictionary
returned by iq_candidate.run, and sequences is the corresponding mapping of
tip names to raw nucleotide strings, including any already placed queries.
No tree inference, placement, group filtering or assignment is performed.
"""

from collections.abc import Mapping
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
import math
import re

from ..core import DNA
from ..visualization.collect import canonical_fasta


@dataclass(frozen=True)
class GroupOrder:
    groups: tuple[str, ...]
    reason: str


class NucleotideGuide:
    def __init__(self, result, sequences, *, molecule="nt"):
        self._fallback = "missing_tree"
        if not isinstance(result, Mapping) or not result:
            return
        if molecule not in ("nt", "aa") or result.get("molecule") != molecule:
            self._fallback = "not_nucleotide"
            return
        text = result.get("newick")
        if not isinstance(text, str) or not text.strip():
            return
        if not isinstance(sequences, Mapping) or any(
            not isinstance(key, str) or not key.isascii() or not key.isprintable()
            or not isinstance(seq, str) or not seq or not DNA.issuperset(seq)
            for key, seq in sequences.items()
        ):
            self._fallback = "invalid_input"
            return
        if (result.get("tree_sha256") != sha256(text.encode()).hexdigest()
                or result.get("input_sha256") != sha256(canonical_fasta(sequences)).hexdigest()):
            self._fallback = "stale_tree"
            return
        if len(text) > 12_000_000 or not re.fullmatch(r"[a-zA-Z0-9_:.(),/+\s-]+;", text):
            self._fallback = "invalid_tree"
            return
        try:
            from Bio import Phylo
            from Bio.Phylo.NewickIO import NewickError
        except ImportError:
            self._fallback = "missing_biopython"
            return

        self._fallback = "invalid_tree"
        try:
            root = Phylo.read(StringIO(text), "newick").root
        except (NewickError, ValueError, RecursionError):
            return
        if root.branch_length is not None and (
            not math.isfinite(root.branch_length) or root.branch_length < 0
        ):
            return
        # Build once, then walk the tree once per query, independent of rooting.
        self._edges = {root: []}
        self._tips = {}
        pending = [root]
        while pending:
            node = pending.pop()
            if not node.clades:
                if not node.name or node.name in self._tips:
                    return
                self._tips[node.name] = node
            if len(node.clades) == 1:
                return
            for child in node.clades:
                length = child.branch_length
                if length is None or not math.isfinite(length) or length < 0:
                    return
                self._edges[node].append((child, length))
                self._edges[child] = [(node, length)]
                pending.append(child)
        if self._tips.keys() == sequences.keys():
            self._fallback = None

    def order(self, query, groups, reference_groups):
        """Sort by nearest independent tip per group. Always return every group."""
        original = tuple(groups)
        if self._fallback:
            return GroupOrder(original, self._fallback)
        if query not in self._tips:
            return GroupOrder(original, "unplaced_query")
        if any(key not in self._tips for key in reference_groups):
            return GroupOrder(original, "missing_reference")

        nearest = dict.fromkeys(original, math.inf)
        stack = [(self._tips[query], None, 0.0)]
        while stack:
            node, parent, distance = stack.pop()
            if not node.clades and node.name != query:
                group = reference_groups.get(node.name)
                if group in nearest:
                    nearest[group] = min(distance, nearest[group])
            for neighbor, length in self._edges[node]:
                if neighbor is not parent:
                    stack.append((neighbor, node, distance + length))

        if not all(map(math.isfinite, nearest.values())):
            return GroupOrder(original, "missing_group")
        ranked = sorted(original, key=nearest.get)
        if len(ranked) > 1 and math.isclose(nearest[ranked[0]], nearest[ranked[1]], abs_tol=1e-12):
            return GroupOrder(original, "tied_groups")
        return GroupOrder(tuple(ranked), "patristic_distance")
