"""Audit an existing, curated, rooted classification tree using metadata only.

The supplied root defines the clades. Branch lengths never determine a genus.
A zero-length internal branch does not establish a separate clade.
"""

from collections import Counter
from hashlib import sha256
from io import StringIO
import math
from pathlib import Path
import re

from . import mirror_catalog


_LABEL = re.compile(r"([A-Z][A-Z0-9_]*[0-9])(?:\.([1-9][0-9]*))?")
_SUFFIX = re.compile(r"[A-Za-z0-9_./+-]*(?:\s*:\s*(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)?")
_MAX_BYTES = 12_000_000


def _read(path):
    try:
        from Bio import Phylo
        from Bio.Phylo.NewickIO import NewickError
    except ImportError as exc:
        raise ValueError("The optional tree audit requires Biopython") from exc

    if path.is_symlink() or not path.is_file() or path.stat().st_size > _MAX_BYTES:
        raise ValueError("Expected a local Newick file up to 12 MB")
    raw = path.read_bytes()
    text = raw.decode("ascii").strip().removeprefix("[&R]").strip()
    # Bio.Phylo can silently discard a token in a malformed label or branch.
    if (not text.startswith("(") or not text.endswith(";")
            or text.count(";") != 1 or re.search(r"[^\s,(]\s*\(", text)
            or any(not _SUFFIX.fullmatch(part.strip()) for part in re.split(r"[(),;]", text))):
        raise ValueError("Invalid rooted Newick classification tree")
    try:
        root = Phylo.read(StringIO(text), "newick").root
    except (NewickError, ValueError, RecursionError) as exc:
        raise ValueError("Invalid rooted Newick classification tree") from exc
    return root, sha256(raw).hexdigest()


def placements(path: Path, keys: set[str]) -> tuple[dict[str, tuple[str, str]], dict]:
    """Suggest a genus only from the smallest clade with two or more independent exemplars."""
    for key in keys:
        label = _LABEL.fullmatch(key) if isinstance(key, str) else None
        if not label or not label[2]:
            raise ValueError("Tree queries must use accession.version")
    root, digest = _read(path)
    catalogue = mirror_catalog.exemplars()
    labels, anchors = {}, {}
    order = [root]
    for node in order:
        length = node.branch_length
        if length is not None and (not math.isfinite(length) or length < 0):
            raise ValueError("Invalid Newick branch length")
        if node.clades:
            if len(node.clades) < 2:
                raise ValueError("Unary classification clade")
            order.extend(node.clades)
            continue
        label = _LABEL.fullmatch(node.name or "")
        if not label or (not label[2] and label[1] not in catalogue):
            raise ValueError("Expected accession.version or a known ICTV exemplar")
        base = label[1]
        if base in labels:
            raise ValueError("Duplicate accession or conflicting versions in tree")
        labels[base] = node.name
        if base in catalogue:
            anchors[node] = catalogue[base][0]

    # Count anchored tips bottom up. An empty genus with a positive count is mixed.
    stats = {}
    for node in reversed(order):
        if node.clades:
            children = [stats[c] for c in node.clades if stats[c][0]]
            genera = {genus for _, genus in children}
            stats[node] = (sum(n for n, _ in children), genera.pop() if len(genera) == 1 else "")
        else:
            stats[node] = (int(node in anchors), anchors.get(node, ""))

    diversity = len(set(anchors.values()))
    verdicts = {root: ("", "no_exemplars")}
    results = {}
    for node in order:
        decision = verdicts.pop(node)
        if node.clades:
            n, genus = stats[node]
            if node is root or node.branch_length != 0:
                if n >= 2:
                    if not genus:
                        decision = ("", "mixed_clade")
                    elif diversity < 2:
                        decision = ("", "no_competing_genus")
                    else:
                        decision = (genus, "concordant_clade")
                elif n == 1 and not decision[0]:
                    decision = ("", "single_exemplar")
            for child in node.clades:
                verdicts[child] = decision
        elif node.name in keys:
            # A known exemplar remains a catalogue lookup, never its own supporting tip.
            results[node.name] = ("", "ictv_exemplar") if node in anchors else decision

    suggested = sum(bool(genus) for genus, _ in results.values())
    return results, {
        "tree_sha256": digest, "ictv_version": mirror_catalog.VERSION,
        "tips": len(labels), "exemplars": len(anchors), "reference_genera": diversity,
        "queries": len(keys), "present": len(results), "missing": len(keys) - len(results),
        "version_mismatches": sum(k.split(".")[0] in labels for k in keys - results.keys()),
        "suggested": suggested, "abstained": len(results) - suggested,
        "reasons": dict(sorted(Counter(reason for _, reason in results.values()).items())),
    }
