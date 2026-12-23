"""Route deferred genus transfers and active no-hit reviews through acquisition."""

import json
import re
from pathlib import Path

from .candidate_state import metadata_only, sha
from .config import GENERA, UNCLASSIFIED
from .core import accession
from .metadata import SPECIES_METADATA
from .registry import encode, parse
from .review_reasons import valid_review_screen


PARTIAL = {"partial_orf1_5prime", "partial_orf1_3prime", "partial_orf1_both"}
PROJECTION_REASONS = {"no_hit", "multiple_species", "exactly_69"}

# Pin the one-time GROUP migration to the original review from run 51108869320.
# A new metadata conflict, even on the same accession, must stay on hold.
GROUP_ORIGIN = "b0069f202e9ce32621216a7f4867e5537a98c946f17817fbd4c003a187a5a667"


def metadata_routes(root, entries):
    """Recollect only the original, untouched automatic Unclassified holds."""
    pending = {key for key, row in entries.items()
               if row.status == "deferred" and row.reason == SPECIES_METADATA
               and row.source == "apply" and not row.in_database and not row.in_history
               and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)}
    if not pending or root is None:
        return {}
    from .review_removal import _verified
    candidates = Path(root) / "candidates"
    found = {}
    for genus in (*GENERA.values(), UNCLASSIFIED):
        folder = candidates / genus
        path = folder / "review.json"
        if any(p.is_symlink() for p in (candidates, folder, path)):
            raise ValueError("Invalid candidate review path: " + genus)
        if not path.is_file():
            continue
        review = json.loads(path.read_bytes())
        if review.get("genus") != genus or review.get("schema") != "scanellome-candidate-review-v1":
            raise ValueError("Invalid candidate review ledger: " + genus)
        for field in ("withdrawn", "start_revisions", "monitored"):
            pending.difference_update(review.get(field, {}))
        for key, row in review["records"].items():
            acc = row["accession"]
            if acc not in pending:
                continue
            if (genus != UNCLASSIFIED or row["status"] != "open"
                    or row.get("origins") != [GROUP_ORIGIN] or row.get("reasons") != [SPECIES_METADATA]
                    or row.get("registry_status_at_hold") not in (None, "deferred")
                    or any(field in row for field in ("recombination", "resolution", "recheck", "prior_holds"))):
                pending.discard(acc)
                continue
            digest = row["sequence_sha256"]
            if not re.fullmatch("[0-9a-f]{64}", digest):
                raise ValueError("Invalid hold digest: " + acc)
            name = "sequences/" + digest + ".fasta"
            path = folder / name
            if not metadata_only(key, row) and (path.parent.is_symlink() or path.is_symlink() or not path.is_file()
                    or not _verified({name: path.read_bytes()}, key, row)):
                raise ValueError("Unverified metadata hold: " + acc)
            found.setdefault(acc, []).append(tuple(row["kinds"]))
    return {acc: UNCLASSIFIED for acc, kinds in found.items()
            if acc in pending and sorted(kinds) == [("download",), ("orf1",)]}


def automatic_partial(row):
    reasons = row.get("reasons", [])
    return (row.get("status") == "rejected" and row.get("kinds") == ["download"]
            and row.get("registry_status_at_hold") == "excluded"
            and len(reasons) == 1 and reasons[0] in PARTIAL
            and row.get("resolution") == {"registry_source": "apply", "registry_reason": reasons[0]})


def partial_routes(root, entries):
    """Retry only automatic exclusions with a verified source observation."""
    keys = {key for key, item in entries.items()
            if item.status == "excluded" and item.reason in PARTIAL and item.source == "apply"
            and not item.in_database and not item.in_history and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)}
    if not keys or root is None:
        return {}
    from .candidate_state import load_candidate
    routed, blocked = {}, set()
    for genus in (*GENERA.values(), UNCLASSIFIED):
        folder = Path(root) / "candidates" / genus
        path = folder / "review.json"
        if folder.is_symlink() or path.is_symlink():
            raise ValueError("Invalid candidate review path: " + genus)
        if not path.is_file():
            continue
        data = json.loads(path.read_bytes())
        for field in ("withdrawn", "start_revisions", "monitored"):
            blocked.update(keys.intersection(data.get(field, {})))
        candidates = [r for r in data["records"].values() if r["accession"] in keys]
        if not candidates:
            continue
        if not any(automatic_partial(r) for r in candidates):
            blocked.update(r["accession"] for r in candidates)
            continue
        bundle = load_candidate(root, genus)
        if not bundle or json.loads(bundle["files"]["review.json"]) != data:
            raise ValueError("Unverified partial review for " + genus)
        members = json.loads(bundle["files"]["members.json"])
        blocked.update(keys.intersection(members))
        for row in candidates:
            acc = row["accession"]
            if (acc in routed or not automatic_partial(row)
                    or row["reasons"] != [entries[acc].reason]):
                blocked.add(acc)
            else:
                routed[acc] = genus
    return {k: v for k, v in routed.items() if k not in blocked}


def destinations(entries, root=None):
    """Legacy other_genus entries have no recorded destination."""
    routes = {"other_genus": UNCLASSIFIED}
    routes.update({"other_genus_" + genus.lower(): genus for genus in GENERA.values()})
    return partial_routes(root, entries) | metadata_routes(root, entries) | {
        key: routes[row.reason]
        for key, row in entries.items()
        if row.reason in routes and row.status == "deferred" and row.source == "apply"
        and not row.in_history and not row.in_database
        and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)
    }


def retry_destinations(root, entries):
    """Find the unique original queue for each automatic, still-open no_hit.

    Keep these distinct from other_genus transfers. A new assignment in a
    different genus must still pass the normal transfer procedure.
    """
    def read(name):
        path = Path(root) / name
        if path.is_symlink() or path.parent.is_symlink() or path.parent.parent.is_symlink():
            raise ValueError("Invalid candidate review path: " + name)
        return path.read_bytes() if path.is_file() else None

    return active_no_hits(read, entries)


def active_no_hits(read, entries):
    """Only automatic no-hit cases can re-enter acquisition."""
    return _review_routes(read, entries)


def projection_routes(read, entries, manual=()):
    """Permit unresolved species reviews in the curation UI, outside the retry queue."""
    for key in manual:
        item = entries.get(key)
        if not item or item.source != "unclassified_curation" or item.in_database or item.in_history:
            raise ValueError("Conflicting manual ownership for " + key)
    return _review_routes(read, entries, manual=manual, projection=True)


def _review_routes(read, entries, *, manual=(), projection=False):
    reasons = PROJECTION_REASONS if projection else {"no_hit"}
    allowed = [[r] for r in reasons]
    pending = {
        key: [row.reason] for key, row in entries.items()
        if row.status == "review" and row.reason in reasons and row.source == "apply"
        and not row.in_history and not row.in_database
        and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)
    }
    # Manual exclusions and deferrals change the registry reason. Keep the original
    # observation available for restore, bound to its version and digest by _source.
    for key in manual:
        if re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key):
            pending[key] = None
    if not pending:
        return {}
    routes, blocked = {}, set()
    for genus in (*GENERA.values(), UNCLASSIFIED):
        prefix = "candidates/" + genus + "/"
        raw = read(prefix + "review.json")
        if raw is None:
            continue
        state = read(prefix + "state.json")
        if state is not None and json.loads(state).get("review_sha256") != sha(raw):
            raise ValueError("Candidate review checksum mismatch: " + genus)
        review = json.loads(raw)
        if review.get("genus") != genus or review.get("schema") != "scanellome-candidate-review-v1":
            raise ValueError("Invalid candidate review ledger: " + genus)
        blocked.update(review.get("withdrawn", {}))
        blocked.update(review.get("start_revisions", {}))
        if projection:
            blocked.update(review.get("monitored", {}))
        for row in review["records"].values():
            key = row["accession"]
            if key not in pending or row["status"] == "superseded":
                continue
            if pending[key] is None:
                pending[key] = row.get("reasons")
            if (row["status"] != "open" or row.get("reasons") not in allowed or row["reasons"] != pending[key]
                    or row.get("registry_status_at_hold") not in (None, "review")
                    or not valid_review_screen(row, species_reviews=projection) or routes.get(key, genus) != genus
                    or projection and ("resolution" in row or "recheck" in row)):
                blocked.add(key)
            else:
                routes[key] = genus
    return {key: genus for key, genus in routes.items() if key not in blocked}


def supplement(client, genus, found, queued, divisions):
    """NCBI excludes named genera from Unclassified. Search queued IDs explicitly."""
    keys = sorted(key for key, target in queued.items() if target == genus)
    for start in range(0, len(keys), 32):
        chunk = keys[start:start + 32]
        term = " OR ".join(key + "[ACCN]" for key in chunk)
        for label, division in divisions.items():
            query = f"({term}) AND {division}[PROP]" if division else term
            hits, details = client.search(genus, term=query)
            if (len(hits) != details["count"] or not set(map(accession, hits)) <= set(chunk)
                    or division and division not in str(details.get("query_translation")).lower()):
                raise ValueError("Invalid search response for the genus queue")
            found[label].setdefault("queue_queries", []).append(details)
            found[label]["ids"] = sorted(set(found[label]["ids"]).union(hits))


def selected_routes(info, queued):
    if info.get("source") != "ncbi":
        return {}
    return {
        accession(key): genus
        for genus in info["genera"]
        for key in info["searches"][genus]["all"]["ids"]
        if queued.get(accession(key)) == genus
    }


def replaceable(before, routes, existing, files, decisions, *, retry_no_hit=None, root=None):
    """Retire a queue entry only inside the transaction writing its new decision."""
    if not routes and not retry_no_hit:
        return before
    entries = parse(before)
    allowed = destinations(entries, root)
    if retry_no_hit:
        pending = retry_destinations(root, entries)
        if routes.keys() & retry_no_hit.keys() or not retry_no_hit.items() <= pending.items():
            raise ValueError("Unverified no_hit retry")
        routes = {**routes, **retry_no_hit}
        allowed.update(retry_no_hit)
    resolved = {item["accession"]: Path(item["target"]).parts[0][3:].split("-")[0]
                for item in files}
    held = {key for key, _, _ in decisions}
    for key, target in routes.items():
        if (key not in allowed or allowed[key] != target or key in existing
                or (key in held) == (key in resolved)
                or key in resolved and (resolved[key] not in GENERA.values()
                                        or target not in (UNCLASSIFIED, resolved[key]))):
            raise ValueError("Unverified genus transfer for " + key)
        del entries[key]
    return encode(entries)
