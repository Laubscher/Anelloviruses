"""Persistent candidate snapshots and a deduplicated sequence review ledger."""

from contextlib import contextmanager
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

from .config import GENERA, sync_directory
from .core import atomic_bytes, read_fasta
from .metadata import version
from .repository import Repository

SCHEMA = "scanellome-candidate-state-v1"
FILES = ("representatives.fasta", "review.json", "review.tsv", "members.json")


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
    if type(generation) is not int or generation < 1:
        raise ValueError("Invalid candidate generation")
    parent = state.get("parent_state_sha256")
    if (generation == 1 and parent is not None) or (generation > 1 and not isinstance(parent, str)):
        raise ValueError("Invalid candidate parent hash")
    if parent is not None and not re.fullmatch(r"[0-9a-f]{64}", parent):
        raise ValueError("Invalid candidate parent hash")
    files = {}
    for name in FILES:
        target = folder / name
        if target.is_symlink() or not target.is_file():
            raise ValueError("Missing regular candidate file: " + name)
        files[name] = target.read_bytes()
    keys = {"representatives.fasta": "representatives_sha256", "review.json": "review_sha256", "review.tsv": "review_tsv_sha256", "members.json": "members_sha256"}
    for name, key in keys.items():
        if sha(files[name]) != state.get(key):
            raise ValueError("Candidate checksum mismatch: " + name)
    review = json.loads(files["review.json"])
    if review.get("schema") != "scanellome-candidate-review-v1" or review.get("genus") != state["genus"] or not isinstance(review.get("records"), dict):
        raise ValueError("Invalid candidate review ledger")
    for key, entry in review["records"].items():
        if entry.get("status") not in {"open", "validated", "rejected", "superseded"} or not re.fullmatch(r"[0-9a-f]{64}", entry.get("sequence_sha256", "")):
            raise ValueError("Invalid candidate review record")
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


def observe_review(review, sequences, *, accession, sequence, reasons, origin, header="", kind="orf1"):
    """Merge a repeated observation without reopening a resolved identical record."""
    digest = sha(sequence.encode("ascii"))
    key = review_key(accession, sequence)
    filename = "sequences/" + digest + ".fasta"
    raw = f">{digest}\n{sequence}\n".encode("ascii")
    sequences[filename] = raw
    fresh = key not in review["records"]
    entry = review["records"].setdefault(key, dict(
        accession=accession, sequence_sha256=digest, sequence_file=filename,
        file_sha256=sha(raw), status="open", reasons=[], origins=[], headers=[], kinds=[],
    ))
    meaningful = fresh or not set(reasons) <= set(entry["reasons"]) or (header and header not in entry["headers"]) or kind not in entry["kinds"]
    for field, values in (("reasons", reasons), ("headers", [header] if header else []), ("kinds", [kind])):
        entry[field] = sorted(set(entry[field]) | set(values))
    if meaningful:
        entry["origins"] = sorted(set(entry["origins"]) | {origin})
    return key


def review_table(review):
    out = io.StringIO()
    writer = csv.writer(out, delimiter="\t", lineterminator="\n")
    writer.writerow(["review_id", "accession", "sequence_sha256", "status", "reasons", "sequence_file"])
    for key, row in sorted(review["records"].items()):
        writer.writerow([key, row["accession"], row["sequence_sha256"], row["status"], ";".join(row["reasons"]), row["sequence_file"]])
    return out.getvalue().encode()


def open_holds(review):
    return {(row["accession"], row["sequence_sha256"]) for row in review["records"].values() if row["status"] in {"open", "rejected"} and "orf1" in row["kinds"]}


def snapshot_files(repo, genus, representatives, members, review, sequences, *, version, counts, previous=None):
    previous = load_candidate(repo, genus) if previous is None else previous
    files = dict(sequences)
    files.update({"representatives.fasta": representatives, "members.json": json_bytes(members), "review.json": json_bytes(review), "review.tsv": review_table(review)})
    old = previous["files"] if previous else {}
    if old and all(old.get(key) == value for key, value in files.items()) and previous["state"]["target_version"] == version and previous["state"]["counts"] == counts:
        return previous["files"], False
    state = dict(
        schema=SCHEMA, genus=genus, target_version=version,
        generation=previous["state"]["generation"] + 1 if previous else 1,
        parent_state_sha256=previous["state_sha256"] if previous else None,
        base_commit=repository(repo).revision(),
        representatives_sha256=sha(representatives), review_sha256=sha(files["review.json"]),
        review_tsv_sha256=sha(files["review.tsv"]), members_sha256=sha(files["members.json"]), counts=counts,
    )
    files["state.json"] = json_bytes(state)
    return files, True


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
        if current.exists() and _bundle(current)["state_sha256"] == plan["new_sha256"]:
            pass
        elif staged.exists() and _bundle(staged)["state_sha256"] == plan["new_sha256"]:
            if current.exists():
                if _bundle(current)["state_sha256"] != plan["old_sha256"] or backup.exists():
                    raise ValueError("Candidate changed outside its transaction")
                current.rename(backup)
                sync_directory(base)
            staged.rename(current)
            sync_directory(base)
        elif backup.exists() and not current.exists():
            backup.rename(current)
            raise ValueError("Candidate staging was lost; previous candidate restored")
        else:
            raise ValueError("Candidate transaction requires recovery")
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
        files, changed = snapshot_files(repo, genus, bundle["files"]["representatives.fasta"], json.loads(bundle["files"]["members.json"]), ledger, {k: v for k, v in bundle["files"].items() if k.startswith("sequences/")}, version=bundle["state"]["target_version"], counts=counts, previous=bundle)
        return install_candidate(repo, genus, files, expected_state_hash=expected_state_hash) if changed else bundle
