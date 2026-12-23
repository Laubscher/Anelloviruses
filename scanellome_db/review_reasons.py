"""Active review reasons and their history on one candidate snapshot."""

from collections import defaultdict
from copy import deepcopy
import json
import re

from .core import accession, records
from .registry import reason_code


_METADATA = {"missing_ictv_status", "ictv_conflict", "invalid_ictv_status",
             "missing_or_conflicting_species_metadata", "host_code_unverified", "host_unverified"}
_RECHECK = _METADATA | {"recheck_assignment_changed", "recheck_unresolved"}
_REFERENCE = re.compile(r"(?:group_)?reference_review=[A-Za-z0-9][A-Za-z0-9_.-]*(?:,[A-Za-z0-9][A-Za-z0-9_.-]*)*")
_QUALITY = re.compile(r"candidate_qc:[a-z][a-z0-9_]*|possible_internal_stop")


def _parts(reasons):
    return [code for reason in reasons for code in reason.split("+")]


def _allowed(reasons, allowed):
    return (isinstance(reasons, list) and bool(reasons) and all(isinstance(r, str) for r in reasons)
            and all(code in allowed or _REFERENCE.fullmatch(code) for code in _parts(reasons)))


def previous_reasons(row):
    active = set(_parts(row.get("reasons", ())))
    return list(dict.fromkeys(code for prior in row.get("prior_holds", ())
                              for code in _parts(prior.get("reasons", ())) if code not in active))


def archive_hold(row):
    fields = ("reasons", "registry_status_at_hold", "origins", "headers", "kinds", "resolution", "recheck")
    previous = {field: deepcopy(row[field]) for field in fields if field in row}
    row.setdefault("prior_holds", []).append(previous)
    return previous


def replace_reasons(row, reasons, status, origin):
    """Replace one decision without changing the identity or open/closed state."""
    if isinstance(reasons, str):
        reasons = [reasons]
    reasons = sorted(set(reasons))
    if row.get("reasons") and (set(row["reasons"]) != set(reasons) or row.get("registry_status_at_hold") != status):
        archive_hold(row)
    row["reasons"] = reasons
    row["registry_status_at_hold"] = status
    if origin:
        row["origins"] = sorted(set(row.get("origins", ())) | {origin})


def valid_review_screen(row, *, species_reviews=False):
    """Require one matching screen on the ORF1 of a multiple-species hold."""
    if not species_reviews or row.get("reasons") != ["multiple_species"] or "orf1" not in row.get("kinds", ()):
        return "recombination" not in row
    result = row.get("recombination")
    digest = row.get("sequence_sha256")
    if (not isinstance(result, dict) or not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest)
            or result.get("sequence_sha256") != digest):
        return False
    labels = result.get("species")
    return (result.get("status") in ("signal", "no_signal", "incomplete")
            and isinstance(labels, list) and all(isinstance(s, str) and s.strip() for s in labels)
            and len(labels) == len(set(labels)) >= 2)


def _cases(review, *, species_reviews=False):
    blocked = set(review.get("withdrawn", {})) | set(review.get("start_revisions", {}))
    active = defaultdict(list)
    for key, row in review["records"].items():
        if row["status"] == "open" and row["accession"] not in blocked:
            active[row["accession"]].append((key, row))
    for acc, items in active.items():
        if any("resolution" in row or not valid_review_screen(row, species_reviews=species_reviews)
               for _, row in items):
            continue
        if sorted(tuple(row.get("kinds", ())) for _, row in items) not in (
                [("orf1",)], [("download", "orf1")], [("download",), ("orf1",)]):
            continue
        key, row = next(item for item in items if "orf1" in item[1]["kinds"])
        if all(other["reasons"] == row["reasons"]
               and other.get("registry_status_at_hold") == row.get("registry_status_at_hold") for _, other in items):
            yield acc, key, row, items


def normalize_review(review, entries):
    """Disentangle legacy mixed holds only when the registry confirms the current reason."""
    changed = 0
    for acc, _, row, items in _cases(review):
        entry = entries.get(acc)
        if (not entry or entry.status != "review" or entry.in_database or entry.in_history
                or row.get("registry_status_at_hold") != "deferred"
                or not isinstance(row["reasons"], list) or not all(isinstance(r, str) for r in row["reasons"])
                or any(not isinstance(item.get("origins"), list) or not all(isinstance(o, str) and o for o in item["origins"])
                       or len(set(item["origins"])) < 2 for _, item in items)):
            continue
        current = [r for r in row["reasons"] if _QUALITY.fullmatch(r)]
        prior = [r for r in row["reasons"] if r not in current]
        if len(current) != 1 or reason_code(current[0]) != entry.reason or not _allowed(prior, _METADATA):
            continue
        for _, item in items:
            archive_hold(item)["reasons"] = prior.copy()
            item["reasons"] = current.copy()
            item["registry_status_at_hold"] = entry.status
            changed += 1
    return changed


def eligible_rechecks(genus, bundle):
    """Identify open metadata holds backed by one verified, unintegrated ORF1."""
    from .review_removal import _checked, _verified

    try:
        files, state = bundle["files"], bundle["state"]
        review = json.loads(_checked(files, state, "review.json"))
        tree = json.loads(_checked(files, state, "tree_snapshot.json"))
        members = json.loads(_checked(files, state, "members.json"))
        if (state["genus"] != genus or review["genus"] != genus
                or review["schema"] != "scanellome-candidate-review-v1"):
            return {}
        reps = [accession(h) for h, _ in records(_checked(files, state, "representatives.fasta").decode())]
        if sorted(reps) != tree["representatives"]:
            return {}
        blocked = set(members) | set(reps) | {row["accession"] for row in tree.get("omitted_records", ())}
        blocked.update(accession(h) for h, _ in records(_checked(files, state, "all_sequences.fasta").decode()))
        blocked.update(m.get("representative") for m in members.values())
        cases = list(_cases(review))
    except (AttributeError, KeyError, TypeError, ValueError):
        return {}
    eligible = {}
    for acc, key, row, items in cases:
        try:
            if acc in blocked or accession(acc) != acc:
                continue
            status = row.get("registry_status_at_hold")
            if row["reasons"] == ["ready_for_validation"]:
                species = row.get("recheck", {}).get("species")
                if (status != "review" or not isinstance(species, str) or not species.strip()
                        or any(item.get("recheck", {}).get("species", species) != species for _, item in items)):
                    continue
            elif status != "deferred" or not _allowed(row["reasons"], _RECHECK):
                continue
            if all(_verified(files, k, item) for k, item in items):
                eligible[key] = acc
        except (AttributeError, KeyError, TypeError, ValueError):
            continue
    return eligible
