"""Change the lead accession of an existing, reviewed candidate cluster."""

import json

from .candidate_state import json_bytes, repository, sha, snapshot_files
from .core import read_ictv
from .ictv_representatives import preferences
from .metadata import annotated_records, fields, group_name, previous, species_name
from .registry import parse
from .representative_review import fasta_bytes


def _digest(record):
    return sha("\n".join(record).encode("ascii"))


def approved_swap(key, published, protected, members, review):
    """Only the exact published record retired by a curator can be absent."""
    if key in protected:
        return False
    history = review.get("representative_swaps", ())
    row = members.get(key, {})
    if (not history or row.get("status") != "eligible"
            or row.get("representative") not in protected
            or row.get("sequence_sha256") != sha(published[1].encode("ascii"))):
        return False
    # Ignore superseded choices. The last retirement must reference this exact release record.
    last = next((i for i in range(len(history) - 1, -1, -1) if history[i].get("old") == key), None)
    if last is None or history[last].get("published_sha256") != _digest(published):
        return False
    parent, sequence = key, row["sequence_sha256"]
    for entry in history[last:]:
        if entry.get("old") != parent:
            continue
        if entry.get("old_sequence_sha256") != sequence:
            return False
        parent, sequence = entry.get("new"), entry.get("new_sequence_sha256")
    if parent not in protected or parent == key:
        return False
    active = members.get(parent, {})
    return (active.get("status") == "eligible" and active.get("representative") == parent
            and sequence == active.get("sequence_sha256") == sha(protected[parent][1].encode("ascii")))


def _move_annotations(ledger, cluster, old, new, members):
    from .candidate_annotations import require

    keys = set(cluster["members"])
    require(not keys.intersection(ledger["conflicts"]) and new not in ledger["rules"],
            "Resolve genotype rule conflicts before changing the representative")
    require(new not in ledger.get("inherited", {}),
            "Confirm the inherited genotype with a cluster annotation before promoting this member")
    require(cluster["values"][old] == cluster["values"][new],
            "Resolve different representative and member genotypes first")
    if old in ledger["rules"]:
        rule = ledger["rules"].pop(old)
        require(rule["sequence_sha256"] == members[old]["sequence_sha256"]
                and rule["value"] == cluster["genotype"]
                and all(rule[k] == cluster[k] for k in ("group", "species")),
                "Review the stale cluster genotype rule")
        ledger["rules"][new] = dict(rule, sequence_sha256=members[new]["sequence_sha256"])
    for bucket in ("applied", "inherited"):
        for key, record in ledger.get(bucket, {}).items():
            if record["representative"] == old:
                require(key in keys and record["sequence_sha256"] == members[key]["sequence_sha256"],
                        "Review stale cluster annotations before changing the representative")
                record["representative"] = new


def swap(repo, genus, bundle, old, new, reason, *, receipt=None):
    """Build one successor snapshot. The caller owns the lease and installation."""
    from .candidate_annotations import _group, _records, annotation_context, ledger_for, require
    from .mirror_catalog import exemplars
    from .nt_direct import measure
    from .nt_store import GroupStore
    from .start_revision import source_file
    from .visualization.protein import translate_public

    repo = repository(repo)
    require(isinstance(reason, str) and 1 <= len(reason.strip()) <= 500 and reason.isprintable(),
            "Enter a reason on one line (1–500 characters)")
    context = annotation_context(genus, bundle)
    cluster = context["clusters"].get(old)
    require(cluster and old != new and new in cluster["members"],
            "Choose an eligible member of the current representative's cluster")
    require(old not in preferences(repo.root, genus) and old not in exemplars(),
            "An ICTV exemplar cannot be replaced here")
    state, files = bundle["state"], bundle["files"]
    review = json.loads(files["review.json"])
    require(sha(files["review.json"]) == state["review_sha256"] and review["genus"] == genus,
            "Refresh the candidate review before changing representatives")
    tree = json.loads(files["tree_snapshot.json"])
    leaders = _records(files["representatives.fasta"])
    rows = _records(files["all_sequences.fasta"])
    members = json.loads(files["members.json"])
    keys = set(cluster["members"])
    require(keys == {k for k, r in members.items() if r.get("representative") == old
                     and r["status"] == "eligible"}
            and keys.intersection(leaders) == {old}, "Incomplete or conflicting cluster membership")
    require(not any(r["accession"] in keys and r["status"] == "open" for r in review["records"].values())
            and not keys.intersection(review.get("withdrawn", {}))
            and not any(key in keys and history and history[-1]["status"] == "pending"
                        for key, history in review.get("start_revisions", {}).items()),
            "Resolve outstanding reviews in this cluster before switching")
    require(not any(r["retained"] == old for r in review.get("representative_merges", {}).values()),
            "Review the existing published representative merge before changing its leader")
    path = previous(repo, genus)
    require(sha(path.read_bytes()) == tree["published_fasta_sha256"], "Published baseline changed")
    published = annotated_records(path, ictv=read_ictv(repo.src))
    require(set(published) == set(tree["published_representatives"]), "Published representatives changed")
    require(old not in published or published[old][1] == rows[old][1],
            "Review the corrected historical representative before replacing it")
    registry = parse(repo.history.read_bytes())
    for key in sorted(keys):
        row, source = members[key], registry.get(key)
        tags = fields(rows[key][0])
        require(source and source.status == "integrated" and source.in_database
                and row["status"] == "eligible" and row.get("representative") == old
                and not row.get("link_review") and not row.get("pending_representative")
                and row["sequence_sha256"] == sha(rows[key][1].encode("ascii"))
                and row["record_sha256"] == _digest(rows[key])
                and tags["GENUS"] == genus and tags["SPECIES"] == cluster["species"]
                and _group(tags) == cluster["group"], "Unverified cluster member " + key)
    for key in (old, new):
        source, _, sequence = source_file(repo, genus, key)
        require(sequence == rows[key][1] and group_name(genus, source.parent.parent.name) == cluster["group"]
                and species_name(genus, source.parent.name) == cluster["species"],
                "Candidate and source differ for " + key)
    translate_public(rows[new][1], new)
    ledger = ledger_for(genus, bundle)
    _move_annotations(ledger, cluster, old, new, members)
    if receipt is not None:
        request_id, entry = receipt
        require(request_id not in ledger["requests"] and entry["status"] == "applied"
                and entry["base_state_sha256"] == bundle["state_sha256"], "Stale or repeated request")
        ledger["requests"][request_id] = entry
    # Preserve all existing cluster members. Coverage is evidence, not a new clustering pass.
    matrix = GroupStore(repo.root, genus)
    coverage = {}
    for key in sorted(keys):
        pair = matrix.lookup(new, key, members[new]["sequence_sha256"], members[key]["sequence_sha256"])
        matches, columns = pair or measure(rows[new][1], rows[key][1])
        coverage[key] = dict(matches=matches, columns=columns)
        members[key]["representative"] = new
    review.setdefault("representative_swaps", []).append(dict(
        old=old, new=new, reason=reason.strip(), version=state["target_version"],
        base_state_sha256=bundle["state_sha256"], cluster_sha256=cluster["cluster_sha256"],
        request_id=receipt[0] if receipt is not None else None,
        published_sha256=_digest(published[old]) if old in published else None,
        old_sequence_sha256=members[old]["sequence_sha256"],
        new_sequence_sha256=members[new]["sequence_sha256"], direct_nt_coverage=coverage,
    ))
    # Keep input order, including the location of the old star and provisional leaders.
    leaders = {new if k == old else k: rows[new] if k == old else v for k, v in leaders.items()}
    tree["representatives"] = sorted(leaders)
    for key, parent in tree.get("curation_links", {}).items():
        if parent == old:
            tree["curation_links"][key] = new
    saved, _ = snapshot_files(
        repo, genus, fasta_bytes(leaders), members, review,
        {k: v for k, v in files.items() if k.startswith("sequences/")},
        version=state["target_version"], counts=state["counts"], previous=bundle,
        tree_files={"tree_snapshot.json": json_bytes(tree), "all_sequences.fasta": files["all_sequences.fasta"]},
        annotations=ledger if receipt is not None or "annotations.json" in files else None,
    )
    return saved
