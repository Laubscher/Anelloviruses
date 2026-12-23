"""Cluster genus candidates while keeping their review decisions independent."""

from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .core import accession, records
from .metadata import fields
from .representative_review import fasta_bytes


def leaders(descriptor):
    return {key for key, parent in descriptor.get("curation_links", {}).items() if key == parent}


def snapshot(files):
    return json.loads(files.get("tree_snapshot.json", b"{}"))


def _scope(header):
    tags = fields(header)
    return tags["GROUP"], tags["SPECIES"]


def _panel(regular, group, species):
    """Unknown species can be covered without inheriting their leader's taxonomy."""
    panel = {}
    for key, (header, seq) in sorted(regular.items()):
        other_group, other_species = _scope(header)
        if group != "n/a" and other_group not in ("n/a", group):
            continue
        if other_species != species:
            if species != "Unclassified" and not species.startswith("Unclassified-"):
                continue
            # Only the internal comparison key is shared. Never export these headers.
            header = header.replace(",SPECIES=" + other_species + ",", ",SPECIES=" + species + ",")
        panel[key] = (header, seq)
    return panel


def rank_projected(rows, regular, links, previous_links):
    """Rank projected members after all representative roles have been fixed."""
    from .nt_direct import measure

    regular_rows = {key: rows[key] for key in regular if key in rows}
    projected = defaultdict(dict)
    members = defaultdict(list)
    for key, parent in links.items():
        scope = _scope(rows[key][0])
        if key == parent:
            projected[scope][key] = rows[key]
        else:
            members[scope].append(key)
    ranked = dict(links)
    for scope, keys in members.items():
        panel = _panel(regular_rows, *scope)
        panel.update(projected[scope])
        for key in keys:
            if links[key] not in panel:
                raise ValueError("Invalid projected representative for " + key)
            sequence = rows[key][1]
            prior = previous_links.get(key)
            ranked[key] = min(panel, key=lambda rep: (
                -Fraction(*measure(sequence, panel[rep][1])), rep != prior, rep
            ))
    return ranked


def assign(rows, added, regular, previous, *, previous_links=None):
    """Reuse the standard protected coverage and three clustering passes per scope."""
    from .representatives import cluster_passes, coverage

    added = set(added)
    existing = {k: rows[k] for k in regular if k in rows}
    groups = defaultdict(dict)
    for key in sorted(added):
        groups[_scope(rows[key][0])][key] = rows[key]
    links = {}
    for (group, species), batch in sorted(groups.items()):
        panel = _panel(existing, group, species)
        retained = {key: batch[key] for key in sorted(batch.keys() & previous)}
        panel.update(retained)
        links.update({key: key for key in retained})
        fresh = {key: row for key, row in batch.items() if key not in retained}
        if not fresh:
            continue
        scores = coverage(fresh, panel, threshold_only=True)
        uncovered = {k: row for k, row in fresh.items() if scores[k][0] < 0.91}
        links.update({k: scores[k][1] for k in fresh if k not in uncovered})
        if not uncovered:
            continue
        tools = [shutil.which(name) for name in ("cd-hit-est", "cd-hit-est-2d")]
        if not all(tools):
            raise ValueError("Install cd-hit-est and cd-hit-est-2d to cluster genus candidates")
        with TemporaryDirectory(prefix="scanellome-curation-") as work:
            _, extra, first, old, last = cluster_passes(uncovered, panel, Path(work), tools, [])
        for key in uncovered:
            root = first[key]
            links[key] = old[root] if root in old else last[root]
        if any(links.get(key) != key for key in extra):
            raise ValueError("Missing candidate representative")
    if set(links) != added or not set(links.values()) <= set(regular) | {k for k, v in links.items() if k == v}:
        raise ValueError("Incomplete genus candidate clustering")
    return rank_projected(rows, regular, links, previous_links or {})


def representative_export(base, before, tree):
    """Append current provisional leaders exactly once, including after undo or moves."""
    old = leaders(before)
    new = leaders(snapshot(tree))
    if not old and not new:
        return base
    selected = {accession(h): (h, s) for h, s in records(base.decode("ascii")) if accession(h) not in old}
    tips = {accession(h): (h, s) for h, s in records(tree["all_sequences.fasta"].decode("ascii"))
            if accession(h) in new}
    selected.update({k: tips[k] for k in sorted(new)})
    if sorted(selected) != snapshot(tree)["representatives"]:
        raise ValueError("Genus candidate leaders differ from the representative FASTA")
    return fasta_bytes(selected)
