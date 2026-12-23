"""Persistent candidate snapshots and a deduplicated sequence review ledger."""

from contextlib import contextmanager
from dataclasses import dataclass
import csv
import fcntl
import hashlib
import io
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import uuid

from .config import GENERA, GROUPS, sync_directory
from .candidate_fasta import check_fasta_scope, sync_export
from .core import accession, atomic_bytes, read_fasta, records
from .metadata import ALPHA_GROUPS, fields, version
from .mirror_catalog import require_publishable
from .repository import Repository
from .sample_metadata import validate_samples

SCHEMA = "scanellome-candidate-state-v1"
FILES = ("representatives.fasta", "review.json", "review.tsv", "members.json")
TREE_FILES = {"all_sequences.fasta": "all_sequences_sha256", "tree_snapshot.json": "tree_snapshot_sha256"}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode()


def repository(value):
    return value if isinstance(value, Repository) else Repository(value)


def _no_links(path):
    if any(p.is_symlink() for p in (path, *path.parents)):
        raise ValueError("Candidate paths cannot have symbolic link ancestors")


def directory(repo, genus):
    if genus not in GENERA.values():
        raise ValueError("Expected a configured genus")
    path = repository(repo).root / "candidates" / genus
    _no_links(path)
    return path


@contextmanager
def candidate_lease(repo):
    """Acquire a nonblocking cycle lease, independent of source read/write locks."""
    repo = repository(repo)
    try:
        common = subprocess.check_output(
            ["git", "rev-parse", "--git-common-dir"], cwd=repo.root,
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
        lock = (repo.root / common).resolve() / "scanellome-candidate.lock"
    except (OSError, subprocess.CalledProcessError):
        lock = repo.root / ".scanellome-candidate.lock"
    descriptor = os.open(lock, os.O_CREAT | os.O_RDWR, 0o600)
    acquired = False
    try:
        try:
            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
            acquired = True
        except BlockingIOError:
            pass
        yield acquired
    finally:
        os.close(descriptor)


def _bundle(folder):
    _no_links(folder)
    if folder.is_symlink():
        raise ValueError("Candidate directories cannot be symbolic links")
    path = folder / "state.json"
    if path.is_symlink() or not path.is_file():
        raise ValueError("Missing regular candidate state.json")
    data = path.read_bytes()
    state = json.loads(data)
    if state.get("schema") != SCHEMA or state.get("genus") not in GENERA.values():
        raise ValueError("Unsupported candidate state")
    version(state.get("target_version", ""))
    generation = state.get("generation")
    if type(generation) is not int or generation < 0:
        raise ValueError("Invalid candidate generation")
    parent = state.get("parent_state_sha256")
    if generation > 1 and parent is None:
        raise ValueError("Invalid candidate parent hash")
    if parent is not None and (not isinstance(parent, str) or not re.fullmatch(r"[0-9a-f]{64}", parent)):
        raise ValueError("Invalid candidate parent hash")
    tree_keys = [key in state for key in TREE_FILES.values()]
    if any(tree_keys) and not all(tree_keys):
        raise ValueError("Incomplete candidate tree snapshot")
    names = (*FILES, *TREE_FILES) if all(tree_keys) else FILES
    if "annotations_sha256" in state:
        names = (*names, "annotations.json")
    if "samples_sha256" in state:
        names = (*names, "samples.json")
    files = {}
    for name in names:
        target = folder / name
        if target.is_symlink() or not target.is_file():
            raise ValueError("Missing regular candidate file: " + name)
        files[name] = target.read_bytes()
    keys = {"representatives.fasta": "representatives_sha256", "review.json": "review_sha256", "review.tsv": "review_tsv_sha256", "members.json": "members_sha256"}
    if all(tree_keys):
        keys.update(TREE_FILES)
    if "annotations_sha256" in state:
        keys["annotations.json"] = "annotations_sha256"
    if "samples_sha256" in state:
        keys["samples.json"] = "samples_sha256"
    for name, key in keys.items():
        if sha(files[name]) != state.get(key):
            raise ValueError("Candidate checksum mismatch: " + name)
    if "annotations.json" in files:
        from .candidate_annotations import validate_annotations
        validate_annotations(state["genus"], json.loads(files["annotations.json"]))
    if "samples.json" in files:
        validate_samples(json.loads(files["samples.json"]))
    if all(tree_keys):
        descriptor = json.loads(files["tree_snapshot.json"])
        all_rows = records(files["all_sequences.fasta"].decode())
        all_records = {accession(header): (header, seq) for header, seq in all_rows}
        rep_rows = records(files["representatives.fasta"].decode())
        rep_records = {accession(header): (header, seq) for header, seq in rep_rows}
        require_publishable(all_records.keys() | rep_records.keys())
        if descriptor.get("schema") != "scanellome-candidate-tree-snapshot-v1" or descriptor.get("fasta") != "candidate_sequences.fasta" or descriptor.get("sha256") != state["all_sequences_sha256"]:
            raise ValueError("Invalid candidate tree snapshot descriptor")
        if (descriptor.get("representatives") != sorted(rep_records)
                or len(rep_rows) != len(rep_records) or len(all_rows) != len(all_records)):
            raise ValueError("Candidate tree record identity mismatch")
        published = descriptor.get("published_representatives")
        if not isinstance(published, list) or not all(isinstance(a, str) for a in published) or published != sorted(set(published)) or not re.fullmatch(r"[0-9a-f]{64}", descriptor.get("published_fasta_sha256", "")):
            raise ValueError("Invalid published candidate tree baseline")
        omitted = {row["accession"] for row in descriptor.get("omitted_records", [])}
        if set(rep_records) - set(all_records) - omitted:
            raise ValueError("Missing candidate representative without an omission")
        if any(all_records[a] != row for a, row in rep_records.items() if a in all_records):
            raise ValueError("Candidate tree changes a representative variant")
        if state.get("counts", {}).get("tree_sequences") != len(all_records) or descriptor.get("groups", {}) != tree_groups(all_rows):
            raise ValueError("Candidate tree snapshot counts differ")
    else:
        check_fasta_scope(files["representatives.fasta"])
    review = json.loads(files["review.json"])
    if review.get("schema") != "scanellome-candidate-review-v1" or review.get("genus") != state["genus"] or not isinstance(review.get("records"), dict):
        raise ValueError("Invalid candidate review ledger")
    # Review FASTA headers are content digests, so use the ledger for their IDs.
    require_publishable(row["accession"] for row in review["records"].values())
    if all(tree_keys):
        members = json.loads(files["members.json"])
        from .genus_overlay import overlay_keys
        overlay_keys(descriptor, all_records, members)
        totals = dict(representatives=len(rep_records),
                      eligible_sequences=sum(row.get("status") == "eligible" for row in members.values()),
                      open_review=sum(row.get("status") == "open" for row in review["records"].values()))
        if any(state["counts"].get(name) != total for name, total in totals.items()):
            raise ValueError("Candidate snapshot counts differ from the representative, member or review records")
    for key, entry in review["records"].items():
        if entry.get("status") not in {"open", "validated", "rejected", "superseded"} or not re.fullmatch(r"[0-9a-f]{64}", entry.get("sequence_sha256", "")):
            raise ValueError("Invalid candidate review record")
        if metadata_only(key, entry):
            continue
        name = entry["sequence_file"]
        if not name.startswith("sequences/") or Path(name).name != entry["sequence_sha256"] + ".fasta" or len(Path(name).parts) != 2:
            raise ValueError("Invalid review sequence path")
        target = folder / name
        _no_links(target)
        if target.is_symlink() or not target.is_file():
            raise ValueError("Missing review sequence: " + name)
        raw = target.read_bytes()
        if sha(raw) != entry["file_sha256"]:
            raise ValueError("Review sequence checksum mismatch: " + name)
        sequence_rows = read_fasta(target)
        if len(sequence_rows) != 1 or sha(sequence_rows[0][1].encode()) != entry["sequence_sha256"] or review_key(entry["accession"], sequence_rows[0][1]) != key:
            raise ValueError("Review sequence identity mismatch")
        files[name] = raw
    files["state.json"] = data
    return dict(state=state, files=files, state_sha256=sha(data))


def load_candidate(repo, genus):
    folder = directory(repo, genus)
    if not folder.exists():
        return None
    result = _bundle(folder)
    if result["state"].get("genus") != genus:
        raise ValueError("Candidate genus does not match its directory")
    return result


def empty_review(genus):
    return dict(schema="scanellome-candidate-review-v1", genus=genus, records={})


def review_key(accession, sequence):
    return sha((accession + "\0" + sha(sequence.encode("ascii"))).encode())


def download_only(entry):
    return entry.get("kinds") == ["download"] and not any(
        "orf1" in hold.get("kinds", ()) for hold in entry.get("prior_holds", ()))


def metadata_only(key, entry):
    """Only an exact download-only observation may omit its FASTA."""
    if "metadata_only" not in entry:
        return False
    digest = entry.get("sequence_sha256", "")
    length = entry.get("sequence_length")
    if (entry["metadata_only"] is not True or not download_only(entry)
            or entry.get("sequence_file") != "" or "file_sha256" in entry
            or "recombination" in entry or type(length) is not int or length < 1
            or not re.fullmatch("[a-f0-9]{64}", digest)
            or sha((entry["accession"] + "\0" + digest).encode()) != key):
        raise ValueError("Invalid metadata-only review record")
    return True


def observe_review(review, sequences, *, accession, sequence, reasons, origin, header="", kind="orf1", source=None):
    """Merge an observation without reopening manual decisions or duplicating FASTAs."""
    require_publishable((accession,), observation=True)
    if source is None:
        digest = sha(sequence.encode("ascii"))
        filename = "sequences/" + digest + ".fasta"
        raw = f">{digest}\n{sequence}\n".encode("ascii")
        sequences[filename] = raw
        details = dict(sequence_file=filename, file_sha256=sha(raw))
    else:
        digest, length = source
        if (kind != "download" or sequence is not None or not re.fullmatch("[a-f0-9]{64}", digest)
                or type(length) is not int or length < 1):
            raise ValueError("Invalid source observation")
        details = dict(metadata_only=True, sequence_file="", sequence_length=length)
    key = sha((accession + "\0" + digest).encode())
    fresh = key not in review["records"]
    entry = review["records"].setdefault(key, dict(
        accession=accession, sequence_sha256=digest, status="open", reasons=[], origins=[],
        headers=[], kinds=[], **details,
    ))
    if entry["status"] == "superseded" and entry.get("resolution", {}).get("action") in {
            "retry_no_hit", "retry_partial", "retry_metadata"}:
        from .review_reasons import archive_hold
        archive_hold(entry)
        for field in ("resolution", "registry_status_at_hold", "recheck"):
            entry.pop(field, None)
        entry.update(status="open", reasons=[], origins=[], headers=[], kinds=[])
    if entry["status"] == "open" and entry["reasons"] and set(reasons) - set(entry["reasons"]) and any(
            origin in prior.get("origins", ()) and set(reasons) <= set(prior.get("reasons", ()))
            and kind in prior.get("kinds", ()) and (not header or header in prior.get("headers", ()))
            for prior in entry.get("prior_holds", ())):
        return key
    if entry.get("metadata_only") and kind == "orf1":
        # The same bytes can be a later independently extracted ORF1.
        entry.pop("metadata_only")
        entry.pop("sequence_length")
        entry.update(sequence_file=filename, file_sha256=sha(raw))
    meaningful = fresh or not set(reasons) <= set(entry["reasons"]) or (header and header not in entry["headers"]) or kind not in entry["kinds"]
    for field, values in (("reasons", reasons), ("headers", [header] if header else []), ("kinds", [kind])):
        entry[field] = sorted(set(entry[field]) | set(values))
    if meaningful:
        entry["origins"] = sorted(set(entry["origins"]) | {origin})
    return key


def supersede_no_hits(review, accessions, observations, entries):
    """Retire retried observations, keeping identical no-hit results stable."""
    if not accessions:
        return
    from .genus_queue import GROUP_ORIGIN
    from .metadata import SPECIES_METADATA
    observed = {}
    for item in observations:
        if item["accession"] in accessions:
            key = (sha((item["accession"] + "\0" + item["source"][0]).encode())
                   if item.get("source") else review_key(item["accession"], item["sequence"]))
            observed.setdefault(key, set()).add(item["kind"])
    for key, row in review["records"].items():
        acc = row["accession"]
        if acc not in accessions or row["status"] != "open":
            continue
        metadata = row["reasons"] == [SPECIES_METADATA] and row["origins"] == [GROUP_ORIGIN]
        if not metadata and row["reasons"] != ["no_hit"]:
            continue
        result = entries[acc]
        if not metadata and result.status == "review" and result.reason == "no_hit" and observed.get(key) == set(row["kinds"]):
            continue
        # Reclassification is not manual approval. Keep normal pre-cluster checks enabled.
        status = "rejected" if result.status == "excluded" and key not in observed else "superseded"
        row.update(status=status, resolution=dict(action="retry_metadata" if metadata else "retry_no_hit",
                                                registry_status=result.status,
                                                registry_reason=result.reason))


def review_table(review):
    from .review_reasons import previous_reasons

    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    columns = ["review_id", "accession", "sequence_sha256", "status", "reasons", "sequence_file"]
    screened = any("recombination" in row for row in review["records"].values())
    if screened:
        columns.extend(["3seq_status", "matching_species", "adjusted_p", "decision", "chosen_species", "reviewer"])
    historical = any(previous_reasons(row) for row in review["records"].values())
    if historical:
        columns.append("previous_reasons")
    writer.writerow(columns)
    for key, row in sorted(review["records"].items()):
        values = [key, row["accession"], row["sequence_sha256"], row["status"], ";".join(row["reasons"]), row["sequence_file"]]
        if screened:
            result, decision = row.get("recombination", {}), row.get("resolution", {})
            values.extend([result.get("status", ""), ";".join(result.get("species", [])),
                           result.get("p_adjusted_screen", ""), decision.get("action", ""),
                           decision.get("species", ""), decision.get("actor", "")])
        if historical:
            values.append(";".join(previous_reasons(row)))
        writer.writerow(values)
    return out.getvalue().encode()


def open_holds(review):
    return {(row["accession"], row["sequence_sha256"]) for row in review["records"].values() if row["status"] in {"open", "rejected"} and "orf1" in row["kinds"]}


def sample_file(previous, samples, *, replace=()):
    source = validate_samples(json.loads(previous))
    if replace:
        source = {k: v for k, v in source.items() if accession(k) not in replace}
    for key, row in validate_samples(samples).items():
        if key not in source:
            source[key] = row
        elif "isolate" not in source[key] and row.get("isolate", "NA") != "NA":
            source[key]["isolate"] = row["isolate"]
    return json_bytes(source)


@dataclass(frozen=True)
class GenerationBase:
    """The last visible state before a cycle, excluding internal recovery checkpoints."""

    target: str | None = None
    number: int = 0
    digest: str | None = None

    @classmethod
    def capture(cls, bundle):
        if not bundle:
            return cls()
        state = bundle["state"]
        return cls(state["target_version"], state["generation"], bundle["state_sha256"])

    def advance(self, target, *, update):
        if self.target != target:
            return 1 if update else 0
        return self.number + 1


def snapshot_files(repo, genus, representatives, members, review, sequences, *, version, counts, previous=None, tree_files=None, annotations=None, samples=None,
                   generation_base=None, update=False):
    from .review_privacy import minimize
    previous = load_candidate(repo, genus) if previous is None else previous
    files = dict(sequences)
    minimize(review, files)
    files.update({"representatives.fasta": representatives, "members.json": json_bytes(members), "review.json": json_bytes(review), "review.tsv": review_table(review)})
    old = previous["files"] if previous else {}
    if tree_files is None:
        tree_files = {name: old[name] for name in TREE_FILES if name in old}
    if tree_files and set(tree_files) != set(TREE_FILES):
        raise ValueError("Incomplete candidate tree snapshot files")
    files.update(tree_files)
    if annotations is not None:
        from .candidate_annotations import validate_annotations
        files["annotations.json"] = json_bytes(validate_annotations(genus, annotations))
    elif "annotations.json" in old:
        files["annotations.json"] = old["annotations.json"]
    # Projected descriptors follow curation and undo. Ordinary sample history stays append-only.
    before = set(json.loads(old.get("tree_snapshot.json", b"{}")).get("curation_overlay", ()))
    after = set(json.loads(tree_files.get("tree_snapshot.json", b"{}")).get("curation_overlay", ()))
    replace = (before - after) | (after & {accession(k) for k in samples or {}})
    if samples or (replace and "samples.json" in old):
        files["samples.json"] = sample_file(old.get("samples.json", b"{}"), samples or {}, replace=replace)
    elif "samples.json" in old:
        files["samples.json"] = old["samples.json"]
    base = generation_base or GenerationBase.capture(previous)
    same_release = bool(previous) and previous["state"]["target_version"] == version
    first_update = update and same_release and previous["state"]["generation"] == 0
    if (same_release and not first_update and previous["state"]["counts"] == counts
            and {key: value for key, value in old.items() if key != "state.json"} == files):
        return previous["files"], False
    state = dict(
        schema=SCHEMA, genus=genus, target_version=version,
        generation=base.advance(version, update=update),
        parent_state_sha256=base.digest,
        base_commit=repository(repo).revision(),
        representatives_sha256=sha(representatives), review_sha256=sha(files["review.json"]),
        review_tsv_sha256=sha(files["review.tsv"]), members_sha256=sha(files["members.json"]), counts=counts,
    )
    state.update({field: sha(files[name]) for name, field in TREE_FILES.items() if name in files})
    if "annotations.json" in files:
        state["annotations_sha256"] = sha(files["annotations.json"])
    if "samples.json" in files:
        state["samples_sha256"] = sha(files["samples.json"])
    files["state.json"] = json_bytes(state)
    return files, True


def tree_groups(rows):
    groups = {}
    for header, _ in rows:
        tags = fields(header)
        if tags["GENUS"] in GROUPS:
            group = ({value: key for key, value in ALPHA_GROUPS.items()}.get(tags["GROUP"])
                     if tags["GENUS"] == GENERA["alpha"] else ("NA" if tags["GROUP"] == "n/a" else tags["GROUP"]))
            if group is None:
                raise ValueError("Unknown candidate tree group: " + tags["GROUP"])
            groups[group] = groups.get(group, 0) + 1
    return dict(sorted(groups.items()))


def filtered_tree_files(bundle, blocked):
    """Remove newly held records from an existing tree snapshot before rebuilding."""
    if not bundle or "tree_snapshot.json" not in bundle["files"]:
        return {}
    files = bundle["files"]
    descriptor = json.loads(files["tree_snapshot.json"])
    rows = records(files["all_sequences.fasta"].decode())
    removed = {accession(header) for header, _ in rows} & set(blocked)
    if not removed:
        return {name: files[name] for name in TREE_FILES}
    kept = [(header, sequence) for header, sequence in rows if accession(header) not in removed]
    data = "".join(f">{header}\n{sequence}\n" for header, sequence in kept).encode("ascii")
    descriptor["sha256"] = sha(data)
    descriptor["groups"] = tree_groups(kept)
    omissions = {row["accession"]: row for row in descriptor.get("omitted_records", [])}
    for key in sorted(removed):
        omissions[key] = dict(accession=key, reason="curation_hold", detail="Excluded from the tree pending candidate refresh")
    descriptor["omitted_records"] = [omissions[key] for key in sorted(omissions)]
    return {"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(descriptor)}


def recover_candidates(repo):
    """Finish an interrupted directory swap while the caller holds the cycle lease."""
    base = repository(repo).root / "candidates"
    _no_links(base)
    _no_links(base / ".transactions")
    for journal in sorted(base.glob(".transactions/*.json")):
        plan = json.loads(journal.read_text())
        genus, token = plan["genus"], plan["token"]
        if genus not in GENERA.values() or not token.isalnum():
            raise ValueError("Invalid candidate transaction")
        current = directory(repo, genus)
        staged, backup = base / ("." + genus + "." + token + ".next"), base / ("." + genus + "." + token + ".before")
        active = _bundle(current) if current.exists() else None
        if not active or active["state_sha256"] != plan["new_sha256"]:
            if not staged.exists() or (incoming := _bundle(staged))["state_sha256"] != plan["new_sha256"]:
                if backup.exists() and not current.exists():
                    backup.rename(current)
                    raise ValueError("Candidate staging was lost; previous candidate restored")
                raise ValueError("Candidate transaction requires recovery")
            if active:
                if active["state_sha256"] != plan["old_sha256"] or backup.exists():
                    raise ValueError("Candidate changed outside its transaction")
                current.rename(backup)
                sync_directory(base)
            staged.rename(current)
            sync_directory(base)
            active = incoming
        # The journal stays live until the derived FASTA matches the installed directory.
        previous = None
        # A crash during cleanup may already have removed some of the old files.
        prior_state = backup / "state.json"
        _no_links(prior_state)
        if prior_state.exists():
            raw = prior_state.read_bytes()
            if sha(raw) != plan["old_sha256"]:
                raise ValueError("Candidate backup changed outside its transaction")
            previous = json.loads(raw)
        sync_export(base.parent, genus, active, previous)
        if backup.exists():
            shutil.rmtree(backup)
        if staged.exists():
            shutil.rmtree(staged)
        journal.unlink()


def install_candidate(repo, genus, files, *, expected_state_hash):
    """Install a checked snapshot with a crash-recoverable directory transaction."""
    repo = repository(repo)
    current = directory(repo, genus)
    old = load_candidate(repo, genus)
    if (old["state_sha256"] if old else None) != expected_state_hash:
        raise ValueError("Candidate changed after preparation")
    base = current.parent
    base.mkdir(parents=True, exist_ok=True)
    token = uuid.uuid4().hex
    staged = base / ("." + genus + "." + token + ".next")
    staged.mkdir()
    try:
        for name, data in files.items():
            parts = Path(name).parts
            if Path(name).is_absolute() or ".." in parts or not parts:
                raise ValueError("Unsafe candidate output path")
            path = staged / name
            path.parent.mkdir(parents=True, exist_ok=True)
            atomic_bytes(path, data)
        new = _bundle(staged)
        sync_export(repo.root, genus, new, old["state"] if old else None, check_only=True)
        tx = base / ".transactions"
        tx.mkdir(exist_ok=True)
        atomic_bytes(tx / (genus + ".json"), json_bytes(dict(genus=genus, token=token, old_sha256=expected_state_hash, new_sha256=new["state_sha256"])))
        recover_candidates(repo)
    except BaseException:
        # A journaled transaction remains recoverable; unjournaled staging is disposable.
        if not (base / ".transactions" / (genus + ".json")).exists() and staged.exists():
            shutil.rmtree(staged)
        raise
    return load_candidate(repo, genus)


def resolve_review(repo, genus, review_id, *, decision, reason, expected_state_hash):
    """Record an explicit resolution after the canonical registry/source is curated."""
    from .registry import parse
    repo = repository(repo)
    if decision not in {"validated", "rejected"} or not reason.strip():
        raise ValueError("Choose validated or rejected and supply a reason")
    with candidate_lease(repo) as acquired:
        if not acquired:
            raise RuntimeError("A candidate cycle is already active")
        recover_candidates(repo)
        bundle = load_candidate(repo, genus)
        if bundle is None or bundle["state_sha256"] != expected_state_hash:
            raise ValueError("Candidate changed before the review decision")
        ledger = json.loads(bundle["files"]["review.json"])
        row = ledger["records"][review_id]
        registry = parse(repo.history.read_bytes())
        entry = registry.get(row["accession"])
        required = "integrated" if decision == "validated" else "excluded"
        if entry is None or entry.status != required:
            raise ValueError(f"First record the explicit {required} decision in the accession registry")
        if decision == "validated":
            matches = [sequence for path in repo.src.glob(f"db_{genus}*/*/*.fasta") for header, sequence in read_fasta(path) if header.split(",")[0].split(".")[0] == row["accession"]]
            if len(matches) != 1 or sha(matches[0].encode()) != row["sequence_sha256"]:
                raise ValueError("Validated review must match the accepted source sequence exactly")
        row.update(status=decision, resolution=dict(reason=reason, registry_reason=entry.reason, registry_source=entry.source))
        counts = dict(bundle["state"]["counts"])
        counts["open_review"] = sum(r["status"] == "open" for r in ledger["records"].values())
        tree_files = filtered_tree_files(bundle, [row["accession"]] if decision == "rejected" else [])
        if tree_files:
            counts["tree_sequences"] = len(records(tree_files["all_sequences.fasta"].decode()))
        files, changed = snapshot_files(repo, genus, bundle["files"]["representatives.fasta"], json.loads(bundle["files"]["members.json"]), ledger, {k: v for k, v in bundle["files"].items() if k.startswith("sequences/")}, version=bundle["state"]["target_version"], counts=counts, previous=bundle, tree_files=tree_files)
        return install_candidate(repo, genus, files, expected_state_hash=expected_state_hash) if changed else bundle
