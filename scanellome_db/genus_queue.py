"""Route isolated, deferred genus mismatches through normal acquisition checks."""

import re
from pathlib import Path

from .config import GENERA, UNCLASSIFIED
from .core import accession
from .registry import encode, parse


def destinations(entries):
    """Legacy other_genus entries have no recorded destination."""
    routes = {"other_genus": UNCLASSIFIED}
    routes.update({"other_genus_" + genus.lower(): genus for genus in GENERA.values()})
    return {
        key: routes[row.reason]
        for key, row in entries.items()
        if row.reason in routes and row.status == "deferred" and row.source == "apply"
        and not row.in_history and not row.in_database
        and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key)
    }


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


def replaceable(before, routes, existing, files, decisions):
    """Retire a queue entry only inside the transaction writing its new decision."""
    if not routes:
        return before
    entries = parse(before)
    allowed = destinations(entries)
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
