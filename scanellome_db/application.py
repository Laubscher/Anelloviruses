"""Resume interrupted updates from a journal without repeating alignments."""

import hashlib
import json
import os
import re
import uuid
from pathlib import Path

from .config import (
    APPLICATION_MARKER,
    locked,
    save_json,
    source_fingerprint,
    sync_directory,
)
from .core import (
    accession,
    atomic_bytes,
    digest,
    fasta_accessions,
    fasta_snapshot,
    write_lines,
)
from .registry import SHORT_ORF1_SOURCE, history_path, parse, refresh_json, update_bytes
from .genus_queue import replaceable


def checksum(data):
    return hashlib.sha256(data).hexdigest()


def prepared_files(src, output, *, short_orf1=None):
    short_orf1 = {} if short_orf1 is None else short_orf1
    if not isinstance(short_orf1, dict):
        raise ValueError("Invalid short ORF1 admissions")
    entries, seen = [], set()
    for path in sorted(output.glob("staging/src/db_*/*/*.fasta")):
        if path.is_symlink() or any(
            p.is_symlink() for p in path.parents if p != output.parent
        ):
            raise ValueError("Cannot add a symbolic link: " + str(path))
        rows, file_sha256 = fasta_snapshot(path)
        if len(rows) != 1:
            raise ValueError("Expected one FASTA record in " + str(path))
        acc = accession(rows[0][0])
        if acc in seen or not re.fullmatch(
            re.escape(acc) + r"(?:\.[A-Za-z0-9_-]+)?\.fasta", path.name
        ):
            raise ValueError("Duplicate accession or mismatched filename for " + acc)
        if acc in short_orf1:
            seq = rows[0][1]
            if not (1500 <= len(seq) < 1800 and checksum(seq.encode()) == short_orf1[acc]):
                raise ValueError("Staged short ORF1 differs from the reviewed sequence")
        seen.add(acc)
        relative = str(Path(path.parents[1].name) / path.parent.name / path.name)
        target = src / relative
        if not target.parent.is_dir() or any(
            p.is_symlink() for p in (target.parent, target.parent.parent)
        ):
            raise ValueError(
                "Missing destination directory or symbolic link in path: " + str(target)
            )
        entries.append(
            {
                "prepared": str(path.relative_to(output)),
                "target": relative,
                "sha256": file_sha256,
                "accession": acc,
            }
        )
    if not short_orf1.keys() <= seen:
        raise ValueError("No matching file for a short ORF1 admission")
    return entries


def publish_file(source, target, transaction):
    """Publish a complete file without overwriting an existing one."""
    temporary = target.with_name("." + target.name + "." + transaction + ".tmp")
    if temporary.is_symlink():
        raise ValueError("The temporary file cannot be a symbolic link")
    try:
        with temporary.open("wb") as stream:
            stream.write(source.read_bytes())
            stream.flush()
            os.fsync(stream.fileno())
        os.link(temporary, target)
        sync_directory(target.parent)
    finally:
        temporary.unlink(missing_ok=True)


def cleanup_temporary(target, transaction):
    temporary = target.with_name("." + target.name + "." + transaction + ".tmp")
    if temporary.is_symlink():
        raise ValueError("The temporary file cannot be a symbolic link")
    if temporary.exists():
        temporary.unlink()
        sync_directory(target.parent)


def validate_state(src, plan, before, after):
    history = history_path(src)
    if history.name != plan.get("history", "acc.csv") or history.read_bytes() not in (
        before,
        after,
    ):
        raise ValueError("Accession history changed outside this update")
    for entry in plan["files"]:
        target = src / entry["target"]
        if target.is_symlink() or (
            target.exists() and digest(target) != entry["sha256"]
        ):
            raise ValueError(
                "Destination changed since the interruption: " + str(target)
            )
    current = source_fingerprint(
        src, ignore=[e["target"] for e in plan["files"]], acc_bytes=before
    )
    if current != plan["source_sha256"]:
        raise ValueError("The database changed outside this update")


def apply_additions(
    src,
    output,
    expected_acc_hash,
    no_complete_orfs=(),
    expected_source_hash=None,
    expected_additions=None,
    registry_decisions=(),
    genus_queue=None,
    retry_no_hit=None,
    short_orf1=None,
):
    genus_queue = genus_queue or {}
    retry_no_hit = retry_no_hit or {}
    short_orf1 = {} if short_orf1 is None else short_orf1
    journal = output / "application.json"
    marker = src / APPLICATION_MARKER
    history = history_path(src)
    registry = history.name == "accessions.tsv"
    backup = output / ("accessions.before.tsv" if registry else "acc.before.csv")
    pending = output / "accessions.after.tsv"
    decisions = [list(row) for row in registry_decisions] if registry else []
    schema = "SCANellome-application-v2" if registry else "SCANellome-application-v1"
    no_complete_orfs = sorted({accession(a) for a in no_complete_orfs})
    entries = prepared_files(src, output, short_orf1=short_orf1)
    if (
        expected_additions is not None
        and {e["prepared"]: e["sha256"] for e in entries} != expected_additions
    ):
        raise ValueError("Staged additions changed before the update")
    if short_orf1 and not registry:
        raise ValueError("Short ORF1 admissions require the accession registry")
    if journal.exists():
        plan = json.loads(journal.read_text())
        if (
            plan.get("schema") != schema
            or plan.get("history", "acc.csv") != history.name
            or plan.get("registry_decisions", []) != decisions
            or plan.get("genus_queue", {}) != genus_queue
            or plan.get("retry_no_hit", {}) != retry_no_hit
            or plan.get("short_orf1", {}) != short_orf1
            or plan.get("src") != str(src)
            or plan.get("files") != entries
            or plan.get("acc_before_sha256") != expected_acc_hash
            or plan.get("no_complete_orfs") != no_complete_orfs
            or (
                expected_source_hash
                and plan.get("source_sha256") != expected_source_hash
            )
        ):
            raise ValueError("The update journal does not match the staged result")
        before = backup.read_bytes()
        if registry:
            after = pending.read_bytes()
            if checksum(after) != plan.get("acc_after_sha256"):
                raise ValueError("The pending accession registry changed")
    else:
        if marker.exists():
            raise ValueError("Finish the other interrupted update first")
        fingerprint = source_fingerprint(src)
        if expected_source_hash and fingerprint != expected_source_hash:
            raise ValueError("The database changed after staging")
        before = history.read_bytes()
        if checksum(before) != expected_acc_hash:
            raise ValueError("Accession history changed after staging")
        for entry in entries:
            if (src / entry["target"]).exists():
                raise ValueError("Destination already exists: " + entry["target"])
        known = (
            set(parse(before))
            if registry
            else {accession(a) for a in before.decode().splitlines() if a.strip()}
        )
        existing = set()
        for fasta in src.glob("db_*/*/*.fasta"):
            if not fasta.parents[1].name.startswith("db_Group"):
                existing.update(fasta_accessions(fasta))
        accepted = {e["accession"] for e in entries}
        if accepted & existing:
            raise ValueError("A staged accession already exists in the database")
        if (genus_queue or retry_no_hit) and not registry:
            raise ValueError("A queued accession requires the accession registry")
        base = replaceable(before, genus_queue, existing, entries, decisions,
                           retry_no_hit=retry_no_hit, root=src.parent)
        if registry and (accepted & known) - genus_queue.keys() - retry_no_hit.keys():
            raise ValueError("A staged accession already exists in the registry")
        missing = sorted((existing | accepted | set(no_complete_orfs)) - known)
        if registry:
            after = update_bytes(
                base, existing, accepted, set(no_complete_orfs), decisions, short_orf1=short_orf1
            )
            if not entries and after == before:
                refresh_json(src)
                return 0, [], []
        elif not entries and not missing:
            return 0, [], []
        plan = {
            "schema": schema,
            "history": history.name,
            "transaction": uuid.uuid4().hex,
            "src": str(src),
            "status": "applying",
            "files": entries,
            "source_sha256": fingerprint,
            "acc_before_sha256": expected_acc_hash,
            "no_complete_orfs": no_complete_orfs,
            "missing": missing,
            "recovered": sorted(existing - known),
            "recorded_no_orf": sorted(
                set(no_complete_orfs) - known - existing - accepted
            ),
        }
        atomic_bytes(backup, before)
        if registry:
            plan["acc_after_sha256"] = checksum(after)
            plan["registry_decisions"] = decisions
            plan["genus_queue"] = genus_queue
            plan["retry_no_hit"] = retry_no_hit
            plan["short_orf1"] = short_orf1
            atomic_bytes(pending, after)
        save_json(journal, plan)
    if checksum(before) != plan["acc_before_sha256"]:
        raise ValueError("The accession history backup changed")
    if not registry:
        after = before
        if plan["missing"]:
            after += b"\n" if before and not before.endswith(b"\n") else b""
            after += "".join(a + "\n" for a in plan["missing"]).encode()
    identity = {"output": str(output), "transaction": plan["transaction"]}
    if marker.exists() and json.loads(marker.read_text()) != identity:
        raise ValueError("Finish the other interrupted update first")
    if plan["status"] != "complete":
        validate_state(src, plan, before, after)
        save_json(marker, identity)
        for entry in entries:
            target = src / entry["target"]
            if not target.exists():
                publish_file(output / entry["prepared"], target, plan["transaction"])
            cleanup_temporary(target, plan["transaction"])
        validate_state(src, plan, before, after)
        if history.read_bytes() != after:
            atomic_bytes(history, after)
        if registry:
            refresh_json(src)
        write_lines(output / "applied_files.txt", [e["target"] for e in entries])
        plan["status"] = "complete"
        save_json(journal, plan)
    elif history.read_bytes() != after:
        raise ValueError("Accession history changed after the interrupted update")
    elif registry:
        refresh_json(src)
    if marker.exists():
        marker.unlink()
        sync_directory(src)
    return len(entries), plan["recovered"], plan["recorded_no_orf"]


def apply_run(repo, output):
    """Apply a staged update or resume it from the journal without realigning."""
    output = Path(output).resolve()
    path = output / "run.json"
    with locked(repo.src, resume=output):
        info = json.loads(path.read_text())
        if info.get("schema") != "scanellome-review-v1" or info.get("status") not in {
            "prepared",
            "applying",
            "applied",
        }:
            raise ValueError("Missing, incompatible or incomplete result")
        if info["status"] == "applied":
            short_orf1 = info.get("short_orf1") or {}
            entries = prepared_files(repo.src, output, short_orf1=short_orf1)
            history = history_path(repo.src)
            if short_orf1 and history.name != "accessions.tsv":
                raise ValueError("Short ORF1 admissions require the accession registry")
            if history.name == "accessions.tsv":
                rows = parse(history.read_bytes())
                known = set(rows)
                integrated = {key for key, row in rows.items() if row.in_database}
                if any(k not in integrated or rows[k].status != "integrated"
                       or rows[k].source != SHORT_ORF1_SOURCE + sha for k, sha in short_orf1.items()):
                    raise ValueError("Applied short ORF1 admission differs from the registry")
                if not {row[0] for row in info.get("registry_decisions", [])} <= known:
                    raise ValueError("An applied accession decision is missing")
            else:
                known = integrated = {
                    accession(a) for a in history.read_text().splitlines() if a.strip()
                }
            for entry in entries:
                target = repo.src / entry["target"]
                if (
                    not target.is_file()
                    or digest(target) != entry["sha256"]
                    or entry["accession"] not in integrated
                ):
                    raise ValueError(
                        "Applied result differs from the database for "
                        + entry["accession"]
                    )
            if not set(info["no_complete_orfs"]) <= known:
                raise ValueError(
                    "Incomplete history of applied records without a complete ORF"
                )
            if history.name == "accessions.tsv":
                refresh_json(repo.src)
            return info
        if repo.metadata_fingerprint() != info["metadata_sha256"]:
            raise ValueError("Annotations or curation decisions changed after staging")
        info["status"] = "applying"
        save_json(path, info)
        count, recovered, no_orf = apply_additions(
            repo.src,
            output,
            info["acc_sha256"],
            info["no_complete_orfs"],
            info["source_sha256"],
            info["additions_sha256"],
            info.get("registry_decisions", []),
            info.get("genus_queue", {}),
            info.get("retry_no_hit", {}),
            short_orf1=info.get("short_orf1", {}),
        )
        info.update(
            status="applied",
            applied_sequences=count,
            acc_recovered_accessions=recovered,
            acc_no_complete_orf_accessions=no_orf,
        )
        save_json(path, info)
    print(
        f"Sequences added={count} existing accessions recovered={len(recovered)} without a complete ORF={len(no_orf)}"
    )
    return info
