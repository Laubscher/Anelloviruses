"""Bind candidate tip downloads and links to the accepted ORF1 records."""

from hashlib import sha256
from pathlib import Path

from .codons import amino_options
from .mirror_catalog import exemplars
from .nt_store import GroupStore


def catalogue(genus, records, repo=None):
    from .candidate_pages import group_of

    # Keep only the original stop and a digest. The alignment already contains
    # all other nucleotides, including ambiguous calls and observed starts.
    tips = {}
    for key, (seq, tags) in records.items():
        end = seq[-3:] if len(seq) % 3 == 0 and amino_options(seq[-3:]) == {"*"} else ""
        tips[key] = dict(sha=sha256(seq.encode("ascii")).hexdigest(), stop=end,
                         group=group_of(genus, tags))
    return tips, GroupStore(Path(repo), genus) if repo is not None else None


def attach(tree, source):
    tree.pop("cluster_orf1", None)
    if not source:
        return
    tips, matrix = source
    visible = {k: dict(tips[k]) for k in tree.get("proposed_metadata", {}) if k in tips}
    locked = set(exemplars()) | set(tree.get("exemplars", []))
    for rep, cluster in tree.get("annotation_context", {}).get("clusters", {}).items():
        if rep not in visible:
            continue
        if rep in locked:
            visible[rep]["exemplar"] = True
        for key in cluster["members"]:
            if key in visible and key != rep and matrix is not None:
                pair = matrix.lookup(rep, key, tips[rep]["sha"], tips[key]["sha"])
                if pair:
                    visible[key]["nt"] = pair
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
    return catalogue(genus, read_fasta(raw, genus), repo)
