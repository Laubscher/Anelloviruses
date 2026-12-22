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


def rank_members(root, genus, current, representatives, members, previous, stage, *,
                 review_links=None, pending_representatives=(), archive=None):
    """Compare eligible members to all final representatives in the same group and species.

    CD-HIT and protected baselines already determined membership eligibility.
    Only rank those links here. Keep the existing link if the panel is incomplete.
    """
    panels = defaultdict(list)
    incomplete = defaultdict(list)
    for key in sorted(pending_representatives):
        # A temporarily withdrawn leader can return after its start review.
        incomplete[_context(genus, current[key])].append(key)
    for rep, record in sorted(representatives.items()):
        context = _context(genus, record)
        if context is None:
            continue
        if not _usable(rep, record, members) or members[rep].get("representative") != rep:
            incomplete[context].append(rep)
        else:
            panels[context].append(rep)

    updates, report, held = {}, [], set()
    matrix = None
    hashes = {k: row.get("sequence_sha256") for k, row in members.items()}
    comparisons = suggestions = 0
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
            missing = ",".join(incomplete.get(context, ()))
            if old not in panel or not _usable(key, record, members):
                reason = "review_unverified_representative" if old not in panel else "review_unverified_member"
                report.append([key, old, old, "", "", reason, missing, "", ""])
                held.add(key)
                continue
            if len(panel) == 1:
                if missing:
                    report.append([key, old, old, "", "", "review_incomplete_panel", missing, "", ""])
                    held.add(key)
                continue
            if matrix is None:
                matrix = stack.enter_context(_open_matrix(root))
            scores = {}
            for rep in panel:
                if archive is None:
                    scores[rep] = matrix.compare(representatives[rep][1], record[1])[0]
                else:
                    scores[rep] = archive.compare(matrix, rep, key, hashes, representatives[rep][1], record[1])
                comparisons += 1
                if comparisons % 512 == 0:
                    matrix.checkpoint()
            prior = previous.get(key, {}).get("representative")
            preferred = prior if prior in panel else old
            best = min(panel, key=lambda rep: (-scores[rep], rep != preferred, rep))
            initial_pct, best_pct = f"{float(scores[old]):.6f}", f"{float(scores[best]):.6f}"
            if missing:
                # Report the best verified alternative without treating a partial
                # comparison as evidence for an assignment or a genotype.
                held.add(key)
                suggestions += 1
                report.append([key, old, old, initial_pct, initial_pct, "review_incomplete_panel",
                               missing, best, best_pct])
                continue
            if old != best:
                updates[key] = best
            report.append([key, old, best, initial_pct, best_pct,
                           "changed" if old != best else "retained", "", "", ""])
    write_tsv(stage / "member_links.tsv",
              ["accession", "initial_representative", "final_representative",
               "initial_identity_pct", "final_identity_pct", "status", "unverified_representatives",
               "suggested_representative", "suggested_identity_pct"], report)
    if review_links is not None:
        review_links.update(held)
    for key, rep in updates.items():
        members[key]["representative"] = rep
    restored = archive.reused if archive else 0
    return dict(member_archive_hits=restored, member_link_changes=len(updates), member_link_review=len(held),
                member_link_suggestions=suggestions,
                member_comparisons=comparisons, member_cache_hits=restored + (matrix.hits if matrix else 0))
