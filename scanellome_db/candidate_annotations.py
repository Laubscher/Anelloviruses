"""Apply reviewed annotations without changing published releases."""

from copy import deepcopy
import csv
import io
import json
from pathlib import Path
import re
import uuid

from .candidate_fasta import check_fasta_scope
from .candidate_state import (
    candidate_lease, install_candidate, json_bytes, load_candidate, recover_candidates,
    repository, sha, snapshot_files,
)
from .config import GENERA, select_genera, source_fingerprint
from .core import accession, atomic_bytes, records
from .metadata import FIELDS, fields
from .mirror_catalog import require_publishable
from .representative_review import fasta_bytes
from .species_numbering import RESTORED_NAMES

SCHEMA = "scanellome-candidate-annotations-v1"
REQUEST_SCHEMA = "scanellome-candidate-annotation-request-v1"
CONTEXT_SCHEMA = "scanellome-candidate-annotation-context-v1"
HASH = re.compile(r"[a-f0-9]{64}")
KEY = re.compile(r"[A-Z][A-Z0-9_]*[0-9](?:\.[0-9]+)?")
REQUEST_DIRECTORY = ".github/requests/candidate-annotations"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def genotype(value):
    require(isinstance(value, str), "GENOTYPE must be text")
    value = value or "n/a"
    require(value == "n/a" or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,63}", value),
            "GENOTYPE must be n/a or 1-64 ASCII letters, digits, dots, underscores or hyphens")
    return value


def host(value):
    require(isinstance(value, str), "HOST must be text")
    value = re.sub(" +", "_", value.strip(" ")) or "n/a"
    require(value == "n/a" or re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,127}", value),
            "HOST must be n/a or 1-128 ASCII letters, digits, dots, underscores or hyphens")
    return value


def empty_annotations(genus):
    return dict(schema=SCHEMA, genus=genus, rules={}, requests={}, applied={}, conflicts={})


def _valid_species_correction(genus, row):
    """Accept only reviewed resolutions, exemplar splits and historical restorations."""
    required = {"sequence_sha256", "group", "species", "previous_species"}
    allowed = (required, required | {"split_exemplar"}, required | {"historical_species"})
    if (not isinstance(row, dict) or set(row) not in allowed
            or not all(isinstance(value, str) and value for value in row.values())
            or not HASH.fullmatch(row["sequence_sha256"])):
        return False
    if "historical_species" in row:
        move = (genus, row["group"], row["previous_species"], row["species"])
        return RESTORED_NAMES.get(move) == row["historical_species"]
    prefix = r"(" + re.escape(genus) + r"_[a-z]+)"
    number = r"([1-9][0-9]*)"
    if "split_exemplar" in row:
        old = re.fullmatch(prefix + number, row["previous_species"])
        new = re.fullmatch(prefix + number, row["species"])
        return bool(KEY.fullmatch(row["split_exemplar"]) and old and new
                    and old[1] == new[1] and old[2] != new[2])
    match = re.fullmatch(prefix + number + "/" + number, row["previous_species"])
    return bool(match and match[2] != match[3] and row["species"] in (match[1] + match[2], match[1] + match[3]))


def validate_annotations(genus, ledger):
    require(isinstance(ledger, dict) and ledger.get("schema") == SCHEMA
            and ledger.get("genus") == genus and genus in GENERA.values(), "Invalid candidate annotation ledger")
    required = {"schema", "genus", "rules", "requests", "applied", "conflicts"}
    require(set(ledger) - {"ictv_corrections", "species_corrections", "inherited"} in (required, required | {"hosts", "host_conflicts"}),
            "Unexpected candidate annotation ledger fields")
    for key in set(ledger) - {"schema", "genus"}:
        require(isinstance(ledger[key], dict), "Invalid candidate annotation " + key)
    for key, row in ledger.get("species_corrections", {}).items():
        require(isinstance(key, str) and KEY.fullmatch(key) and _valid_species_correction(genus, row),
                "Invalid reviewed species correction")
    for key, row in ledger.get("ictv_corrections", {}).items():
        require(isinstance(key, str) and KEY.fullmatch(key) and isinstance(row, dict)
                and set(row) == {"sequence_sha256", "group", "species", "previous_ictv", "value"}
                and isinstance(row["sequence_sha256"], str) and HASH.fullmatch(row["sequence_sha256"])
                and isinstance(row["group"], str) and row["group"]
                and isinstance(row["species"], str) and row["species"].startswith(genus + "_")
                and (row["previous_ictv"], row["value"]) in (("False", "True"), ("True", "False")),
                "Invalid reviewed ICTV correction")
    for key, row in ledger.get("hosts", {}).items():
        require(isinstance(key, str) and KEY.fullmatch(key) and isinstance(row, dict)
                and set(row) == {"sequence_sha256", "group", "species", "previous_host", "value"},
                "Invalid host annotation")
        require(host(row["value"]) == row["value"] and isinstance(row["sequence_sha256"], str)
                and HASH.fullmatch(row["sequence_sha256"])
                and all(isinstance(row[k], str) and row[k] for k in ("group", "species", "previous_host"))
                and not any(c in row["previous_host"] for c in ",=\r\n"), "Invalid host annotation context")
    for rep, row in ledger["rules"].items():
        require(isinstance(rep, str) and KEY.fullmatch(rep) and isinstance(row, dict), "Invalid annotated representative")
        require(set(row) == {"field", "value", "sequence_sha256", "group", "species"}
                and row["field"] == "GENOTYPE", "Unsupported candidate annotation field")
        require(genotype(row["value"]) == row["value"], "Noncanonical GENOTYPE value")
        require(isinstance(row["sequence_sha256"], str) and HASH.fullmatch(row["sequence_sha256"])
                and all(isinstance(row[k], str) and row[k] for k in ("group", "species")), "Invalid annotation context")
    for request_id, row in ledger["requests"].items():
        require(isinstance(request_id, str) and _request_id(request_id), "Invalid annotation request ID")
        require(isinstance(row, dict) and set(row) == {"request_sha256", "status", "reason", "base_state_sha256"}
                and row["status"] in {"applied", "rejected"} and isinstance(row["reason"], str)
                and isinstance(row["request_sha256"], str) and HASH.fullmatch(row["request_sha256"])
                and isinstance(row["base_state_sha256"], str) and HASH.fullmatch(row["base_state_sha256"]),
                "Invalid annotation request receipt")
    for key, row in ledger["applied"].items():
        require(isinstance(key, str) and KEY.fullmatch(key) and isinstance(row, dict), "Invalid applied annotation")
        require(set(row) == {"representative", "sequence_sha256", "group", "species", "value", "previous_genotype"}
                and row["representative"] in ledger["rules"], "Invalid applied annotation representative")
        require(isinstance(row["sequence_sha256"], str) and HASH.fullmatch(row["sequence_sha256"])
                and all(isinstance(row[k], str) and row[k] for k in ("group", "species")), "Invalid applied annotation context")
        genotype(row["value"])
        require(isinstance(row["previous_genotype"], str) and row["previous_genotype"]
                and not any(c in row["previous_genotype"] for c in ",=\r\n"), "Invalid previous genotype")
    for key, row in ledger.get("inherited", {}).items():
        require(isinstance(key, str) and KEY.fullmatch(key) and key not in ledger["applied"]
                and isinstance(row, dict) and set(row) == {"representative", "sequence_sha256", "value"}
                and isinstance(row["representative"], str) and KEY.fullmatch(row["representative"])
                and row["representative"] != key and isinstance(row["sequence_sha256"], str)
                and HASH.fullmatch(row["sequence_sha256"]) and row["value"] != "n/a"
                and genotype(row["value"]) == row["value"], "Invalid inherited genotype")
    for field, rules in (("conflicts", "rules"), ("host_conflicts", "hosts")):
        for key, row in ledger.get(field, {}).items():
            require(key in ledger[rules] and isinstance(row, dict) and set(row) == {"reason"}
                    and isinstance(row["reason"], str), "Invalid annotation conflict")
    return ledger


def _request_id(value):
    try:
        return str(uuid.UUID(value)) == value
    except (ValueError, TypeError, AttributeError):
        return False


def ledger_for(genus, bundle):
    if bundle and "annotations.json" in bundle["files"]:
        return deepcopy(validate_annotations(genus, json.loads(bundle["files"]["annotations.json"])))
    return empty_annotations(genus)


def _records(data):
    result = {}
    for header, sequence in records(data.decode("ascii")):
        key = accession(header)
        require(KEY.fullmatch(key) and key not in result, "Invalid or repeated candidate accession")
        fields(header)
        result[key] = (header, sequence)
    return result


def _group(tags):
    from .metadata import canonical_group
    return canonical_group(tags["GENUS"], tags["GROUP"])


def _context(record):
    tags = fields(record[0])
    return dict(sequence_sha256=sha(record[1].encode("ascii")), group=_group(tags), species=tags["SPECIES"])


def _same_context(record, reference):
    return all(reference.get(key) == value for key, value in _context(record).items())


def _with_tag(record, field, value):
    tags = fields(record[0])
    tags[field] = value
    return (record[0].split(",", 1)[0] + "".join("," + key + "=" + tags[key] for key in FIELDS), record[1])


def normalize_he_group(record):
    """Normalize the legacy He alias only in candidate copies of retained records."""
    tags = fields(record[0])
    group = _group(tags)
    if tags["GENUS"] == GENERA["he"] and tags["GROUP"] != group:
        return _with_tag(record, "GROUP", group)
    return record


def with_genotype(record, value):
    return _with_tag(record, "GENOTYPE", value)


def _restore_hosts(values, ledger):
    restored = dict(values)
    for key, rule in ledger.get("hosts", {}).items():
        record = restored.get(key)
        if record and _same_context(record, rule) and fields(record[0])["HOST"] == rule["value"]:
            restored[key] = _with_tag(record, "HOST", rule["previous_host"])
    return restored


def source_metadata(values, ledger):
    return _restore_hosts(restore_genotypes(values, ledger), ledger)


def restore_genotypes(values, ledger):
    restored = dict(values)
    for key, record in values.items():
        inherited = ledger.get("inherited", {}).get(key)
        if (inherited and sha(record[1].encode("ascii")) == inherited["sequence_sha256"]
                and fields(record[0])["GENOTYPE"] == inherited["value"]):
            restored[key] = with_genotype(record, "n/a")
        prior = ledger["applied"].get(key)
        if prior and fields(record[0])["GENOTYPE"] == prior["value"]:
            restored[key] = with_genotype(record, prior["previous_genotype"] if _same_context(record, prior) else "n/a")
    return restored


def _inherit_genotypes(genus, current, representatives, members, ledger):
    """Fill blanks from verified direct links. Never promote or relabel a representative."""
    parents = {}
    for rep, record in representatives.items():
        row = members.get(rep, {})
        if (rep in ledger["rules"] or row.get("status") != "eligible"
                or row.get("representative") != rep
                or row.get("sequence_sha256") != sha(record[1].encode("ascii"))):
            continue
        tags = fields(record[0])
        if tags["GENUS"] == genus and tags["GENOTYPE"] != "n/a":
            parents[rep] = tags
    inherited = {}
    for key, row in members.items():
        rep = row.get("representative")
        if (key in representatives or key not in current or row.get("status") != "eligible"
                or row.get("link_review") or rep not in parents or key in ledger["rules"]):
            continue
        record, parent = current[key], parents[rep]
        tags = fields(record[0])
        if (tags["GENOTYPE"] != "n/a" or tags["GENUS"] != genus
                or tags["SPECIES"] != parent["SPECIES"] or _group(tags) != _group(parent)
                or row.get("sequence_sha256") != sha(record[1].encode("ascii"))):
            continue
        value = genotype(parent["GENOTYPE"])
        current[key] = with_genotype(record, value)
        inherited[key] = dict(representative=rep, sequence_sha256=row["sequence_sha256"], value=value)
    if inherited or "inherited" in ledger:
        ledger["inherited"] = inherited


def apply_rules(genus, current, representatives, members, ledger, *, stable_only=False,
                inherit=False, fresh_source=False, reviewed=()):
    """Annotate stored coverage links without changing sequences or assignments."""
    ledger = deepcopy(validate_annotations(genus, ledger))
    # A new documented value can equal the last inherited label.
    current = dict(current) if fresh_source else restore_genotypes(current, ledger)
    representatives = restore_genotypes(representatives, ledger)
    applied, conflicts = {}, {}
    for rep, rule in ledger["rules"].items():
        if rep not in representatives or not _same_context(representatives[rep], rule):
            conflicts[rep] = dict(reason="Representative sequence, group or species changed; annotation requires review")
            continue
        covered = {key for key, row in members.items() if row.get("status") == "eligible" and row.get("representative") == rep}
        covered.add(rep)
        for key in sorted(covered):
            record = representatives.get(key) if key == rep else current.get(key)
            if record is None:
                continue
            tags = fields(record[0])
            if tags["GENUS"] != genus or _group(tags) != rule["group"] or tags["SPECIES"] != rule["species"]:
                conflicts[rep] = dict(reason="Cluster metadata changed; affected records were not annotated")
                continue
            if stable_only and key != rep and members[key].get("sequence_sha256") != sha(record[1].encode("ascii")):
                continue
            prior = ledger["applied"].get(key, {})
            authorized = (prior.get("representative") == rep and _same_context(record, prior)
                          and prior.get("previous_genotype") == tags["GENOTYPE"])
            if (key != rep and members[key].get("link_review") and rep not in reviewed and not authorized):
                conflicts[rep] = dict(reason="Unverified representative link. Review " + key)
                continue
            if (key != rep and tags["GENOTYPE"] not in ("n/a", rule["value"])
                    and rep not in reviewed and not authorized):
                conflicts[rep] = dict(reason="Documented member genotype retained. Review " + key)
                continue
            changed = with_genotype(record, rule["value"])
            applied[key] = dict(representative=rep, **_context(record), value=rule["value"], previous_genotype=tags["GENOTYPE"])
            if key in current:
                if key != rep:
                    current[key] = changed
                elif current[key][1] == record[1]:
                    source_tags = fields(current[key][0])
                    if _group(source_tags) == _group(tags) and all(source_tags[field] == tags[field] for field in ("GENUS", "SPECIES")):
                        current[key] = with_genotype(current[key], rule["value"])
                    else:
                        conflicts[rep] = dict(reason="Source representative group or species changed; source annotation requires review")
            if key == rep:
                representatives[key] = changed
    ledger["applied"], ledger["conflicts"] = applied, conflicts
    if inherit or "inherited" in ledger:
        _inherit_genotypes(genus, current, representatives, members, ledger)
    if "hosts" in ledger:
        ledger["host_conflicts"] = {}
        for key, rule in ledger["hosts"].items():
            if key not in representatives and members.get(key, {}).get("status") != "eligible":
                continue
            for rows in (representatives, current):
                if key not in rows:
                    continue
                record = rows[key]
                tags = fields(record[0])
                if (tags["GENUS"] != genus or not _same_context(record, rule)
                        or tags["HOST"] not in (rule["previous_host"], rule["value"])):
                    ledger["host_conflicts"][key] = dict(reason="Accession metadata or sequence changed. Review the host.")
                    continue
                rows[key] = _with_tag(record, "HOST", rule["value"])
    return current, representatives, ledger


def published_compatible(rep, published, candidate, ledger, *, ictv=None, exemplar_species=None):
    if published == candidate:
        return True
    if candidate is None:
        return False
    tags, original = fields(candidate[0]), fields(published[0])
    if tags["ICTV"] != original["ICTV"]:
        rule = ledger.get("ictv_corrections", {}).get(rep)
        folder = tags["SPECIES"].replace("_", "-", 1).replace("/", "%")
        if (not rule or not _same_context(candidate, rule)
                or accession(candidate[0]) != rep or tags["GENUS"] != ledger["genus"]
                or original["ICTV"] != rule["previous_ictv"] or tags["ICTV"] != rule["value"]
                or ictv is None or str(ictv.get(folder)) != rule["value"]):
            return False
        candidate = _with_tag(candidate, "ICTV", original["ICTV"])
    for field, rule in (("GENOTYPE", ledger.get("rules", {}).get(rep)), ("HOST", ledger.get("hosts", {}).get(rep))):
        if tags[field] != original[field]:
            if not rule or not _same_context(candidate, rule) or tags[field] != rule["value"]:
                return False
            candidate = _with_tag(candidate, field, original[field])
    if tags["SPECIES"] != original["SPECIES"]:
        rule = ledger.get("species_corrections", {}).get(rep)
        folder = tags["SPECIES"].replace("_", "-", 1)
        if (not _valid_species_correction(tags["GENUS"], rule)
                or accession(candidate[0]) != rep or tags["GENUS"] != ledger.get("genus")
                or not _same_context(candidate, rule) or original["SPECIES"] != rule["previous_species"]
                or ictv is None):
            return False
        if "historical_species" in rule:
            old_folder = original["SPECIES"].replace("_", "-", 1)
            if (original["ICTV"] != "False" or tags["ICTV"] != "False"
                    or ictv.get(old_folder) is not False or ictv.get(folder) is not False):
                return False
        elif tags["ICTV"] != "True" or ictv.get(folder) is not True:
            return False
        elif "split_exemplar" in rule:
            if (original["ICTV"] != "True" or ictv.get(original["SPECIES"].replace("_", "-", 1)) is not True
                    or (exemplar_species or {}).get(rule["split_exemplar"]) != tags["SPECIES"]):
                return False
        candidate = _with_tag(candidate, "SPECIES", original["SPECIES"])
    return candidate == published or candidate == normalize_he_group(published)


def annotation_context(genus, bundle):
    """Return exact editable clusters from an accepted, hash-checked snapshot."""
    state, files = bundle["state"], bundle["files"]
    require(state.get("genus") == genus and genus in GENERA.values(), "Candidate annotation genus mismatch")
    require(sha(files["state.json"]) == bundle["state_sha256"] and json.loads(files["state.json"]) == state,
            "Candidate state checksum mismatch")
    for name, key in (("representatives.fasta", "representatives_sha256"), ("all_sequences.fasta", "all_sequences_sha256"),
                      ("members.json", "members_sha256")):
        require(name in files and sha(files[name]) == state.get(key), "Refresh candidates before annotating clusters")
    if "annotations.json" in files:
        require(sha(files["annotations.json"]) == state.get("annotations_sha256"), "Candidate annotation checksum mismatch")
    representatives = _records(files["representatives.fasta"])
    sequence_records = _records(files["all_sequences.fasta"])
    members = json.loads(files["members.json"])
    require(isinstance(members, dict), "Invalid candidate cluster map")
    from .genus_overlay import overlay_keys
    overlay = set()
    if "tree_snapshot_sha256" in state:
        require(sha(files["tree_snapshot.json"]) == state["tree_snapshot_sha256"], "Candidate tree checksum mismatch")
        overlay = overlay_keys(json.loads(files["tree_snapshot.json"]), sequence_records, members)
    for key, row in members.items():
        require(isinstance(row, dict), "Invalid candidate cluster membership")
        require(row.get("status") != "eligible" or key in representatives or key in sequence_records,
                "Eligible candidate cluster membership is absent from the tree snapshot")
    from .start_revision import pending_links
    waiting = pending_links(json.loads(files.get("review.json", b"{}")))
    clusters = {rep: {rep} for rep in representatives if rep not in overlay}
    hosts = {}
    for key, record in sequence_records.items():
        tags = fields(record[0])
        require(tags["GENUS"] == genus, "Candidate annotation genus mismatch")
        if key in overlay:
            continue
        hosts[key] = tags["HOST"]
        if key in representatives:
            require(record == representatives[key], "Representative variant differs from the candidate tree")
            continue
        row = members.get(key)
        if key in waiting:
            leader, digest = waiting[key]
            require(isinstance(row, dict) and row.get("status") == "eligible"
                    and row.get("representative") is None and row.get("pending_representative") == leader
                    and leader not in representatives and leader not in sequence_records
                    and digest == row.get("sequence_sha256") == sha(record[1].encode("ascii")),
                    "Stale pending representative membership")
            continue
        require(isinstance(row, dict) and row.get("status") == "eligible"
                and row.get("representative") in representatives
                and row.get("sequence_sha256") == sha(record[1].encode("ascii")),
                "Incomplete or stale candidate cluster membership")
        rep = row["representative"]
        parent = fields(representatives[rep][0])
        require(_group(tags) == _group(parent) and all(tags[field] == parent[field] for field in ("GENUS", "SPECIES")),
                "Candidate cluster crosses a species or group")
        clusters[rep].add(key)
    ledger = ledger_for(genus, bundle)
    result = {}
    conflicts = deepcopy(ledger["conflicts"])
    for rep, keys in sorted(clusters.items()):
        # A representative omitted from the tree is read-only until its input is resolved.
        if rep not in sequence_records:
            continue
        keys = sorted(keys)
        cluster_rows = [(key, *sequence_records[key]) for key in keys]
        digest = sha(json_bytes(dict(genus=genus, representative=rep, records=cluster_rows)))
        values = {key: fields(sequence_records[key][0])["GENOTYPE"] for key in keys}
        if values[rep] != "n/a":
            different = [key for key in keys if values[key] not in ("n/a", values[rep])]
            if different:
                conflicts.setdefault(rep, dict(reason="Different member genotypes retained. Review "
                                                + ", ".join(different[:10])))
        result[rep] = dict(representative=rep, members=keys, count=len(keys), cluster_sha256=digest,
                           genotype=values[rep], genotypes=sorted(set(values.values())), values=values,
                           **_context(representatives[rep]))
    return dict(schema=CONTEXT_SCHEMA, genus=genus, state_sha256=bundle["state_sha256"],
                generation=state["generation"], target_version=state["target_version"],
                request_path=REQUEST_DIRECTORY + "/" + genus + ".json", clusters=result,
                hosts=hosts, host_conflicts=deepcopy(ledger.get("host_conflicts", {})),
                receipts=deepcopy(ledger["requests"]), conflicts=conflicts)


def _validate_request(value, genus):
    require(isinstance(value, dict) and set(value) == {"schema", "genus", "request_id", "base_state_sha256", "edits"}
            and value["schema"] == REQUEST_SCHEMA and value["genus"] == genus, "Invalid candidate annotation request")
    require(_request_id(value["request_id"]), "Expected a canonical UUID request ID")
    require(isinstance(value["base_state_sha256"], str) and HASH.fullmatch(value["base_state_sha256"]), "Invalid annotation base state")
    require(isinstance(value["edits"], list) and 1 <= len(value["edits"]) <= 5000, "Expected 1-5000 annotation edits")
    seen = set()
    seen_hosts = set()
    for row in value["edits"]:
        if isinstance(row, dict) and row.get("field") == "REPRESENTATIVE":
            require(len(value["edits"]) == 1 and set(row) == {
                "representative", "field", "value", "cluster_sha256", "reason"
            }, "Submit one representative change separately")
            require(all(isinstance(row[k], str) and KEY.fullmatch(row[k])
                        for k in ("representative", "value")) and row["representative"] != row["value"],
                    "Choose a different cluster member")
            require(isinstance(row["reason"], str) and 0 < len(row["reason"].strip()) <= 500
                    and row["reason"].isprintable(), "Enter a short single-line reason")
            require(isinstance(row["cluster_sha256"], str) and HASH.fullmatch(row["cluster_sha256"]),
                    "Invalid cluster checksum")
            continue
        if isinstance(row, dict) and row.get("field") == "HOST":
            require(set(row) == {"accession", "field", "value"}, "HOST applies to a single accession")
            key = row["accession"]
            require(isinstance(key, str) and KEY.fullmatch(key) and key not in seen_hosts,
                    "Repeated or invalid host accession")
            seen_hosts.add(key)
            host(row["value"])
            continue
        require(isinstance(row, dict) and set(row) == {"representative", "field", "value", "cluster_sha256"}, "Invalid annotation edit")
        rep = row["representative"]
        require(isinstance(rep, str) and KEY.fullmatch(rep) and rep not in seen, "Repeated or invalid annotated representative")
        seen.add(rep)
        require(row["field"] == "GENOTYPE", "Only GENOTYPE annotations may target a cluster")
        genotype(row["value"])
        require(isinstance(row["cluster_sha256"], str) and HASH.fullmatch(row["cluster_sha256"]), "Invalid cluster checksum")
    return value


def _store(repo, genus, bundle, ledger, *, apply, reviewed=()):
    files, state = bundle["files"], bundle["state"]
    representatives = _records(files["representatives.fasta"])
    current = _records(files["all_sequences.fasta"])
    members = json.loads(files["members.json"])
    if apply:
        if "hosts" in ledger:
            previous = ledger_for(genus, bundle)
            current = _restore_hosts(current, previous)
            representatives = _restore_hosts(representatives, previous)
        current, representatives, ledger = apply_rules(genus, current, representatives, members, ledger, reviewed=reviewed)
        for key, record in current.items():
            if key in members:
                members[key]["record_sha256"] = sha((record[0] + "\n" + record[1]).encode("ascii"))
    data = fasta_bytes(current)
    descriptor = json.loads(files["tree_snapshot.json"])
    descriptor["sha256"] = sha(data)
    tree_files = {"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(descriptor)}
    saved, changed = snapshot_files(
        repo, genus, fasta_bytes(representatives), members, json.loads(files["review.json"]),
        {key: raw for key, raw in files.items() if key.startswith("sequences/")},
        version=state["target_version"], counts=state["counts"], previous=bundle,
        tree_files=tree_files, annotations=ledger,
    )
    return install_candidate(repo, genus, saved, expected_state_hash=bundle["state_sha256"]) if changed else bundle


def export_snapshot(repo, genus, bundle, output, *, prior=None):
    """Export the committed candidate without running sequence comparisons."""
    output = Path(output)
    output.mkdir(parents=True)
    files, state = bundle["files"], bundle["state"]
    representatives = _records(files["representatives.fasta"])
    if not representatives:
        return None
    require_publishable(representatives)
    check_fasta_scope(files["all_sequences.fasta"])
    previous = set(_records(prior["files"]["representatives.fasta"])) if prior else set(representatives)
    summary = dict(genus=genus, all_sequences=state["counts"]["tree_sequences"], final_representatives=len(representatives),
                   previous_representatives=len(previous), added_representatives=len(representatives.keys() - previous),
                   removed_representatives=len(previous - representatives.keys()))
    manifest = dict(schema="scanellome-representatives-v1", genus=genus, version=state["target_version"],
                    preview=False, candidate_mode=True, status="complete", source_sha256=source_fingerprint(repo.src),
                    metadata_sha256=repo.metadata_fingerprint(), summary=summary,
                    candidate_tree=json.loads(files["tree_snapshot.json"]))
    atomic_bytes(output / (genus + "_" + state["target_version"] + ".fasta"), files["representatives.fasta"])
    atomic_bytes(output / "candidate_sequences.fasta", files["all_sequences.fasta"])
    atomic_bytes(output / "run.json", json_bytes(manifest))
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(summary)
    writer.writerow(summary.values())
    atomic_bytes(output / "summary.tsv", stream.getvalue().encode("ascii"))
    return str(output)


def finalize_export_metadata(repo, exports, *, metadata_before, source_before):
    """Seal batch exports after permitted annotation ledger changes finish."""
    require(repo.metadata_fingerprint(include_annotations=False) == metadata_before
            and source_fingerprint(repo.src) == source_before,
            "Repository inputs changed during candidate annotation processing")
    fingerprint = repo.metadata_fingerprint()
    for item in exports:
        if item.get("status") != "ready" or not item.get("export"):
            continue
        path = Path(item["export"]) / "run.json"
        manifest = json.loads(path.read_bytes())
        require(manifest.get("source_sha256") == source_before, "Candidate export source differs from the checked batch")
        manifest["metadata_sha256"] = fingerprint
        atomic_bytes(path, json_bytes(manifest))


def apply_requests(repo, output, genera=None):
    """Apply current annotation requests, preserving rejected request receipts."""
    repo = repository(repo)
    output = repo.output(output)
    require(repo.src not in output.parents and repo.fasta not in output.parents
            and repo.root / "candidates" not in output.parents, "Save annotation reports outside database and candidate directories")
    explicit = genera is not None
    request_root = repo.root / REQUEST_DIRECTORY
    if explicit:
        selected = select_genera(genera)
    else:
        require(not request_root.is_symlink(), "Annotation request directory cannot be a symlink")
        selected = sorted(path.stem for path in request_root.glob("*.json"))
    with candidate_lease(repo) as acquired:
        if not acquired:
            return dict(schema="scanellome-candidate-cycle-v1", status="skipped", reason="busy", exports=[], changed_files=[])
        recover_candidates(repo)
        metadata_before = repo.metadata_fingerprint(include_annotations=False)
        source_before = source_fingerprint(repo.src)
        output.mkdir(parents=True)
        result = dict(schema="scanellome-candidate-cycle-v1", status="ready", base_commit=repo.revision(), exports=[], changed_files=[], requests=[])
        for genus in selected:
            path = request_root / (genus + ".json")
            try:
                require(genus in GENERA.values(), "Unknown candidate annotation request genus")
                before = bundle = load_candidate(repo, genus)
                require(bundle is not None, "Refresh this genus before annotating it")
                require(not any(p.is_symlink() for p in (path, *path.parents)) and path.is_file()
                        and path.stat().st_size <= 4 * 1024 * 1024, "Expected a regular annotation request no larger than 4 MiB")
                raw = path.read_bytes()
                request = _validate_request(json.loads(raw), genus)
                checksum = sha(raw)
                ledger = ledger_for(genus, bundle)
                receipt = ledger["requests"].get(request["request_id"])
                replacement = None
                if receipt:
                    require(receipt["request_sha256"] == checksum, "Request ID was reused with different contents")
                    if not explicit:
                        result["requests"].append(dict(genus=genus, status="skipped", request_id=request["request_id"], reason="already_processed"))
                        continue
                    status, reason = receipt["status"], receipt["reason"]
                else:
                    status, reason = "applied", ""
                    receipt = dict(request_sha256=checksum, status=status, reason=reason,
                                   base_state_sha256=request["base_state_sha256"])
                    try:
                        require(request["base_state_sha256"] == bundle["state_sha256"], "Candidate changed after the tree was displayed; reload before saving")
                        context = annotation_context(genus, bundle)
                        hosts = {}
                        tips = None
                        for edit in request["edits"]:
                            if edit["field"] == "HOST":
                                key = edit["accession"]
                                require(key in context["hosts"], "Host accession is absent from the candidate tree")
                                if tips is None:
                                    tips = _records(bundle["files"]["all_sequences.fasta"])
                                prior = ledger.get("hosts", {}).get(key)
                                previous = context["hosts"][key]
                                if prior and previous == prior["value"] and _same_context(tips[key], prior):
                                    previous = prior["previous_host"]
                                hosts[key] = dict(**_context(tips[key]), previous_host=previous, value=host(edit["value"]))
                                continue
                            cluster = context["clusters"].get(edit["representative"])
                            require(cluster is not None and cluster["cluster_sha256"] == edit["cluster_sha256"], "Representative cluster changed; reload before saving")
                            if edit["field"] == "REPRESENTATIVE":
                                from .representative_swap import swap
                                require(edit["value"] in cluster["members"], "Choose a member of this cluster")
                                replacement = swap(repo, genus, bundle, edit["representative"], edit["value"],
                                                   edit["reason"].strip(), receipt=(request["request_id"], receipt))
                        if hosts:
                            ledger.setdefault("host_conflicts", {})
                            ledger.setdefault("hosts", {}).update(hosts)
                        for edit in request["edits"]:
                            if edit["field"] != "GENOTYPE":
                                continue
                            cluster = context["clusters"][edit["representative"]]
                            ledger["rules"][edit["representative"]] = dict(field="GENOTYPE", value=genotype(edit["value"]),
                                **{key: cluster[key] for key in ("sequence_sha256", "group", "species")})
                    except ValueError as exc:
                        status, reason = "rejected", str(exc)
                    require(path.read_bytes() == raw, "Annotation request changed during processing")
                    if replacement is not None and status == "applied":
                        bundle = install_candidate(repo, genus, replacement, expected_state_hash=bundle["state_sha256"])
                    else:
                        ledger["requests"][request["request_id"]] = dict(receipt, status=status, reason=reason)
                        reviewed = {e["representative"] for e in request["edits"] if e["field"] == "GENOTYPE"}
                        bundle = _store(repo, genus, bundle, ledger, apply=status == "applied", reviewed=reviewed)
                for name, data in bundle["files"].items():
                    if before["files"].get(name) != data:
                        result["changed_files"].append("candidates/" + genus + "/" + name)
                destination = output / "representatives" / genus
                export = export_snapshot(repo, genus, bundle, destination, prior=before)
                result["exports"].append(dict(genus=genus, version=bundle["state"]["target_version"], status="ready",
                    annotation_status=status, generation=bundle["state"]["generation"], state_sha256=bundle["state_sha256"], export=export))
                report = dict(genus=genus, request_id=request["request_id"], status=status, reason=reason)
                if replacement is not None and status == "applied":
                    change = json.loads(bundle["files"]["review.json"])["representative_swaps"][-1]
                    added = change["additional_representatives"]
                    promoted = {change["new"], *added}
                    links = change["assignments"]
                    report["swap"] = dict(
                        old=change["old"], new=change["new"], checked=len(links), additional=added,
                        redirected=sum(v["representative"] not in promoted for v in links.values()),
                        representatives=bundle["state"]["counts"]["representatives"])
                result["requests"].append(report)
            except (ValueError, OSError, KeyError, UnicodeError) as exc:
                result["status"] = "incomplete"
                result["requests"].append(dict(genus=genus, status="failed", reason=str(exc)))
        try:
            finalize_export_metadata(repo, result["exports"], metadata_before=metadata_before, source_before=source_before)
        except (ValueError, OSError) as exc:
            result["status"] = "incomplete"
            result["metadata_error"] = str(exc)
        if not result["exports"] and result["status"] == "ready":
            result["status"] = "skipped"
        result["changed_files"] = sorted(set(result["changed_files"]))
        atomic_bytes(output / "cycle.json", json_bytes(result))
        return result
