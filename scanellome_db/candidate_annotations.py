"""Apply reviewed metadata to persistent representative clusters."""

from copy import deepcopy
import csv
import io
import json
from pathlib import Path
import re
import uuid

from .candidate_state import (
    candidate_lease, install_candidate, json_bytes, load_candidate, recover_candidates,
    repository, sha, snapshot_files,
)
from .config import GENERA, select_genera, source_fingerprint
from .core import accession, atomic_bytes, records
from .metadata import FIELDS, fields
from .representative_review import fasta_bytes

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


def empty_annotations(genus):
    return dict(schema=SCHEMA, genus=genus, rules={}, requests={}, applied={}, conflicts={})


def validate_annotations(genus, ledger):
    require(isinstance(ledger, dict) and ledger.get("schema") == SCHEMA
            and ledger.get("genus") == genus and genus in GENERA.values(), "Invalid candidate annotation ledger")
    require(set(ledger) == {"schema", "genus", "rules", "requests", "applied", "conflicts"},
            "Unexpected candidate annotation ledger fields")
    for key in ("rules", "requests", "applied", "conflicts"):
        require(isinstance(ledger[key], dict), "Invalid candidate annotation " + key)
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
    for key, row in ledger["conflicts"].items():
        require(key in ledger["rules"] and isinstance(row, dict) and set(row) == {"reason"}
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
    if tags["GENUS"] in {"Hetorquevirus", "Sadetorquevirus"} and tags["GROUP"] == tags["GENUS"]:
        return "n/a"
    return tags["GROUP"]


def _context(record):
    tags = fields(record[0])
    return dict(sequence_sha256=sha(record[1].encode("ascii")), group=_group(tags), species=tags["SPECIES"])


def _same_context(record, reference):
    return all(reference.get(key) == value for key, value in _context(record).items())


def with_genotype(record, value):
    tags = fields(record[0])
    tags["GENOTYPE"] = value
    return (record[0].split(",", 1)[0] + "".join("," + key + "=" + tags[key] for key in FIELDS), record[1])


def restore_genotypes(values, ledger):
    restored = dict(values)
    for key, record in values.items():
        prior = ledger["applied"].get(key)
        if prior and fields(record[0])["GENOTYPE"] == prior["value"]:
            restored[key] = with_genotype(record, prior["previous_genotype"] if _same_context(record, prior) else "n/a")
    return restored


def apply_rules(genus, current, representatives, members, ledger, *, stable_only=False):
    """Annotate stored coverage links without changing sequences or assignments."""
    ledger = deepcopy(validate_annotations(genus, ledger))
    current = restore_genotypes(current, ledger)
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
    return current, representatives, ledger


def published_compatible(rep, published, candidate, ledger):
    if published == candidate:
        return True
    rule = ledger["rules"].get(rep)
    if candidate is None or not rule or not _same_context(candidate, rule):
        return False
    tags = fields(candidate[0])
    return tags["GENOTYPE"] == rule["value"] and with_genotype(candidate, fields(published[0])["GENOTYPE"]) == published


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
    for key, row in members.items():
        require(isinstance(row, dict), "Invalid candidate cluster membership")
        require(row.get("status") != "eligible" or key in representatives or key in sequence_records,
                "Eligible candidate cluster membership is absent from the tree snapshot")
    clusters = {rep: {rep} for rep in representatives}
    for key, record in sequence_records.items():
        if key in representatives:
            require(record == representatives[key], "Representative variant differs from the candidate tree")
            continue
        row = members.get(key)
        require(isinstance(row, dict) and row.get("status") == "eligible"
                and row.get("representative") in representatives
                and row.get("sequence_sha256") == sha(record[1].encode("ascii")),
                "Incomplete or stale candidate cluster membership")
        rep = row["representative"]
        tags, parent = fields(record[0]), fields(representatives[rep][0])
        require(_group(tags) == _group(parent) and all(tags[field] == parent[field] for field in ("GENUS", "SPECIES")),
                "Candidate cluster crosses a species or group")
        clusters[rep].add(key)
    ledger = ledger_for(genus, bundle)
    result = {}
    for rep, keys in sorted(clusters.items()):
        # A representative omitted from the tree is read-only until its input is resolved.
        if rep not in sequence_records:
            continue
        keys = sorted(keys)
        cluster_rows = [(key, *sequence_records[key]) for key in keys]
        digest = sha(json_bytes(dict(genus=genus, representative=rep, records=cluster_rows)))
        values = {key: fields(sequence_records[key][0])["GENOTYPE"] for key in keys}
        result[rep] = dict(representative=rep, members=keys, count=len(keys), cluster_sha256=digest,
                           genotype=values[rep], genotypes=sorted(set(values.values())), values=values,
                           **_context(representatives[rep]))
    return dict(schema=CONTEXT_SCHEMA, genus=genus, state_sha256=bundle["state_sha256"],
                generation=state["generation"], target_version=state["target_version"],
                request_path=REQUEST_DIRECTORY + "/" + genus + ".json", clusters=result,
                receipts=deepcopy(ledger["requests"]), conflicts=deepcopy(ledger["conflicts"]))


def _validate_request(value, genus):
    require(isinstance(value, dict) and set(value) == {"schema", "genus", "request_id", "base_state_sha256", "edits"}
            and value["schema"] == REQUEST_SCHEMA and value["genus"] == genus, "Invalid candidate annotation request")
    require(_request_id(value["request_id"]), "Expected a canonical UUID request ID")
    require(isinstance(value["base_state_sha256"], str) and HASH.fullmatch(value["base_state_sha256"]), "Invalid annotation base state")
    require(isinstance(value["edits"], list) and 1 <= len(value["edits"]) <= 5000, "Expected 1-5000 annotation edits")
    seen = set()
    for row in value["edits"]:
        require(isinstance(row, dict) and set(row) == {"representative", "field", "value", "cluster_sha256"}, "Invalid annotation edit")
        rep = row["representative"]
        require(isinstance(rep, str) and KEY.fullmatch(rep) and rep not in seen, "Repeated or invalid annotated representative")
        seen.add(rep)
        require(row["field"] == "GENOTYPE", "Only GENOTYPE annotations are currently supported")
        genotype(row["value"])
        require(isinstance(row["cluster_sha256"], str) and HASH.fullmatch(row["cluster_sha256"]), "Invalid cluster checksum")
    return value


def _store(repo, genus, bundle, ledger, *, apply):
    files, state = bundle["files"], bundle["state"]
    representatives = _records(files["representatives.fasta"])
    current = _records(files["all_sequences.fasta"])
    members = json.loads(files["members.json"])
    if apply:
        current, representatives, ledger = apply_rules(genus, current, representatives, members, ledger)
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


def export_snapshot(repo, genus, bundle, output):
    """Export the committed candidate without running sequence comparisons."""
    output = Path(output)
    output.mkdir(parents=True)
    files, state = bundle["files"], bundle["state"]
    representatives = _records(files["representatives.fasta"])
    if not representatives:
        return None
    summary = dict(genus=genus, all_sequences=state["counts"]["tree_sequences"], final_representatives=len(representatives),
                   previous_representatives=len(representatives), added_representatives=0, removed_representatives=0)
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
                if receipt:
                    require(receipt["request_sha256"] == checksum, "Request ID was reused with different contents")
                    if not explicit:
                        result["requests"].append(dict(genus=genus, status="skipped", request_id=request["request_id"], reason="already_processed"))
                        continue
                    status, reason = receipt["status"], receipt["reason"]
                else:
                    status, reason = "applied", ""
                    try:
                        require(request["base_state_sha256"] == bundle["state_sha256"], "Candidate changed after the tree was displayed; reload before saving")
                        context = annotation_context(genus, bundle)
                        for edit in request["edits"]:
                            cluster = context["clusters"].get(edit["representative"])
                            require(cluster is not None and cluster["cluster_sha256"] == edit["cluster_sha256"], "Representative cluster changed; reload before saving")
                        for edit in request["edits"]:
                            cluster = context["clusters"][edit["representative"]]
                            ledger["rules"][edit["representative"]] = dict(field="GENOTYPE", value=genotype(edit["value"]),
                                **{key: cluster[key] for key in ("sequence_sha256", "group", "species")})
                    except ValueError as exc:
                        status, reason = "rejected", str(exc)
                    ledger["requests"][request["request_id"]] = dict(request_sha256=checksum, status=status, reason=reason,
                                                                   base_state_sha256=request["base_state_sha256"])
                    require(path.read_bytes() == raw, "Annotation request changed during processing")
                    bundle = _store(repo, genus, bundle, ledger, apply=status == "applied")
                for name, data in bundle["files"].items():
                    if before["files"].get(name) != data:
                        result["changed_files"].append("candidates/" + genus + "/" + name)
                destination = output / "representatives" / genus
                export = export_snapshot(repo, genus, bundle, destination)
                result["exports"].append(dict(genus=genus, version=bundle["state"]["target_version"], status="ready",
                    annotation_status=status, generation=bundle["state"]["generation"], state_sha256=bundle["state_sha256"], export=export))
                result["requests"].append(dict(genus=genus, request_id=request["request_id"], status=status, reason=reason))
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
