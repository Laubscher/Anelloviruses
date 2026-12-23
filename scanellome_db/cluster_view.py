"""Bind candidate tip downloads and links to the accepted ORF1 records."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path

from .codons import amino_options
from .mirror_catalog import exemplars
from .nt_store import GroupStore


def catalogue(genus, records, repo=None, *, snapshot=None):
    from .candidate_pages import group_of

    # Keep only the original stop and a digest. The alignment already contains
    # all other nucleotides, including ambiguous calls and observed starts.
    tips = {}
    for key, (seq, tags) in records.items():
        end = seq[-3:] if len(seq) % 3 == 0 and amino_options(seq[-3:]) == {"*"} else ""
        tips[key] = dict(sha=sha256(seq.encode("ascii")).hexdigest(), stop=end,
                         group=group_of(genus, tags))
    matrix = GroupStore(Path(repo), genus) if repo is not None else None
    projected = defaultdict(list)
    if snapshot and snapshot.get("curation_links"):
        from .genus_overlay import overlay_keys
        from .nt_direct import measure

        overlay_keys(snapshot, records, {})
        for key, rep in snapshot["curation_links"].items():
            if rep not in tips:
                continue
            projected[rep].append(key)
            if key != rep:
                pair = matrix.lookup(rep, key, tips[rep]["sha"], tips[key]["sha"]) if matrix else None
                # Unassigned groups can lack a stored block. Only measure the recorded link.
                tips[key]["nt"] = pair or measure(records[rep][0], records[key][0])
    return tips, matrix, projected


def attach(tree, source):
    tree.pop("cluster_orf1", None)
    tree.pop("projected_clusters", None)
    if not source:
        return
    tips, matrix, projected = source
    visible = {k: dict(tips[k]) for k in tree.get("proposed_metadata", {}) if k in tips}
    locked = set(exemplars()) | set(tree.get("exemplars", []))
    editable = tree.get("annotation_context", {}).get("clusters", {})
    for rep, cluster in editable.items():
        if rep not in visible:
            continue
        if rep in locked:
            visible[rep]["exemplar"] = True
        for key in cluster["members"]:
            if key in visible and key != rep and matrix is not None:
                pair = matrix.lookup(rep, key, tips[rep]["sha"], tips[key]["sha"])
                if pair:
                    visible[key]["nt"] = pair
    # Keep the editable cluster hashes and the source registry untouched.
    for rep, extra in projected.items():
        regular = editable.get(rep, {}).get("members", [])
        members = sorted(set(regular).union(extra))
        if rep not in members or not all(key in visible for key in members):
            continue
        tree.setdefault("projected_clusters", {})[rep] = dict(
            representative=rep, members=members, count=len(members))
    if visible:
        tree["cluster_orf1"] = visible


def from_pages(directory, genus, state, repo):
    from .publication import read_fasta

    path = directory / "all_sequences.fasta"
    if not state.get("all_sequences_sha256") or not path.is_file():
        return None
    if path.is_symlink() or directory.is_symlink():
        raise ValueError("Candidate ORF1 files cannot use symlinks")
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != state["all_sequences_sha256"]:
        return None
    snapshot = None
    descriptor = directory / "tree_snapshot.json"
    if state.get("tree_snapshot_sha256") and descriptor.is_file() and not descriptor.is_symlink():
        data = descriptor.read_bytes()
        if sha256(data).hexdigest() == state["tree_snapshot_sha256"]:
            candidate = json.loads(data)
            if candidate.get("sha256") == state["all_sequences_sha256"]:
                snapshot = candidate
    return catalogue(genus, read_fasta(raw, genus), repo, snapshot=snapshot)
