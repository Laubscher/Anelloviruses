"""Rank direct links after the representative set is final."""
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path

from . import align
from .candidate_annotations import _group
from .candidate_state import sha
from .core import write_tsv
from .metadata import fields


def _context(genus, record):
    tags = fields(record[0])
    if (tags["GENUS"] != genus or tags["SPECIES"].lower() in
            {"n/a", "na", "unknown", "unclassified"}):
        return None
    return _group(tags), tags["SPECIES"]


def _usable(key, record, members):
    row = members.get(key, {})
    if (row.get("status") != "eligible"
            or row.get("sequence_sha256") != sha(record[1].encode("ascii"))):
        return False
    try:
        align.coding_translation(record[1])
    except ValueError:
        return False
    return True


def _open_matrix(root):
    from .screening.identity import IdentityMatrix

    path = Path(root).absolute() / "work" / "2026.2" / "clusters" / "identity.sqlite3"
    if path.is_symlink() or path.resolve() != path:
        raise ValueError("Unexpected symbolic link in the identity cache path")
    path.parent.mkdir(parents=True, exist_ok=True)
    return IdentityMatrix(path)


def rank_members(root, genus, current, representatives, members, previous, stage):
    """Compare eligible members to all final representatives in the same group and species.

    CD-HIT and protected baselines already determined membership eligibility.
    Only rank those links here. Keep the existing link if the panel is incomplete.
    """
    panels = defaultdict(list)
    incomplete = set()
    for rep, record in sorted(representatives.items()):
        context = _context(genus, record)
        if context is None:
            continue
        panels[context].append(rep)
        if (not _usable(rep, record, members) or members[rep].get("representative") != rep):
            incomplete.add(context)

    updates, report = {}, []
    matrix = None
    comparisons = held = 0
    with ExitStack() as stack:
        for key, row in sorted(members.items()):
            if key in representatives or row.get("status") != "eligible":
                continue
            old = row.get("representative")
            if old is None and row.get("pending_representative"):
                continue
            record = current[key]
            context = _context(genus, record)
            panel = panels.get(context, ())
            if old not in panel or context in incomplete or not _usable(key, record, members):
                report.append([key, old, old, "", "", "review_incomplete_panel_or_member"])
                held += 1
                continue
            if len(panel) == 1:
                continue
            if matrix is None:
                matrix = stack.enter_context(_open_matrix(root))
            scores = {}
            for rep in panel:
                scores[rep] = matrix.compare(representatives[rep][1], record[1])[0]
                comparisons += 1
                if comparisons % 512 == 0:
                    matrix.checkpoint()
            prior = previous.get(key, {}).get("representative")
            preferred = prior if prior in panel else old
            best = min(panel, key=lambda rep: (-scores[rep], rep != preferred, rep))
            if old != best:
                updates[key] = best
            report.append([key, old, best, f"{float(scores[old]):.6f}", f"{float(scores[best]):.6f}",
                           "changed" if old != best else "retained"])
    write_tsv(stage / "member_links.tsv",
              ["accession", "initial_representative", "final_representative",
               "initial_identity_pct", "final_identity_pct", "status"], report)
    for key, rep in updates.items():
        members[key]["representative"] = rep
    return dict(member_link_changes=len(updates), member_link_review=held,
                member_comparisons=comparisons, member_cache_hits=matrix.hits if matrix else 0)
