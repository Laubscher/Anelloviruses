"""Read-only review of stored member-to-representative identities."""

import json

from . import align, identity_store
from .candidate_annotations import ledger_for
from .candidate_state import repository, sha


def audit(repo, genus, bundle):
    """Report current links without ranking, aligning or modifying records.

    Identity measurements can survive annotation changes. Reuse only the
    assigned pair, with the same method and both current sequence digests.
    """
    state, files = bundle["state"], bundle["files"]
    if (state["genus"] != genus or sha(files["members.json"]) != state["members_sha256"]
            or ("annotations.json" in files and
                sha(files["annotations.json"]) != state.get("annotations_sha256"))):
        raise ValueError("Candidate link audit input mismatch")
    members = json.loads(files["members.json"])
    inherited = ledger_for(genus, bundle).get("inherited", {})
    links, wanted = {}, {}
    for accession, member in members.items():
        rep = member.get("representative")
        if member.get("status") != "eligible" or not rep or accession == rep:
            continue
        rule = inherited.get(accession, {})
        current = (rule.get("representative") == rep
                   and rule.get("sequence_sha256") == member["sequence_sha256"])
        links[accession] = dict(representative=rep, identity_pct=None, status="unmeasured",
                                incomplete_panel=bool(member.get("link_review")),
                                inherited=rule["value"] if current else "")
        parent = members.get(rep, {})
        if parent.get("status") == "eligible" and parent.get("representative") == rep:
            wanted[tuple(sorted((accession, rep)))] = accession

    root = repository(repo).root
    if not wanted or not (root / "identities" / genus).exists():
        return links
    index = identity_store.read_index(root, genus)
    if index["method"] != align.METHOD:
        return links
    for a, b, _, _, _, _, _, _, m, n, _, ha, hb, _ in identity_store.iter_rows(root, genus, index):
        key = wanted.get((a, b))
        if key is None or ha != members[a]["sequence_sha256"] or hb != members[b]["sequence_sha256"]:
            continue
        matches, denominator = int(m), int(n)
        links[key].update(identity_pct=100 * matches / denominator,
                          status="below_90" if 10 * matches < 9 * denominator else "ok")
    return links
