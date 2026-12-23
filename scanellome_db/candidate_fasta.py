"""Derive the versioned candidate FASTA from its own representative snapshot."""

import hashlib
import io
from pathlib import Path

from .config import GENERA, sync_directory
from .core import atomic_bytes
from .metadata import version
from .mirror_catalog import require_publishable


def check_fasta_scope(data):
    """Check headers without materializing or decoding whole sequence records."""
    with io.TextIOWrapper(io.BytesIO(data), encoding="utf-8-sig") as stream:
        require_publishable(line[1:] for line in map(str.strip, stream) if line.startswith(">"))


def export_name(genus, state):
    if genus not in GENERA.values() or state.get("genus") != genus:
        raise ValueError("Versioned candidate FASTA requires the matching genus")
    label = state.get("target_version", "")
    version(label)
    return f"candidates/{genus}_{label}.fasta"


def export_changes(genus, state, data, previous, read):
    """Plan changes only at paths owned by the old and new candidate states."""
    new = export_name(genus, state)
    old = export_name(genus, previous) if previous else None
    if hashlib.sha256(data).hexdigest() != state.get("representatives_sha256"):
        raise ValueError("Versioned candidate FASTA differs from the selected representatives")
    check_fasta_scope(data)
    changes = {}
    existing = read(new)
    if existing != data:
        if existing is not None and (old != new or hashlib.sha256(existing).hexdigest() != previous["representatives_sha256"]):
            raise ValueError("Refusing to overwrite an unrelated FASTA at " + new)
        changes[new] = data
    if old and old != new:
        earlier = read(old)
        if earlier is not None:
            if hashlib.sha256(earlier).hexdigest() != previous["representatives_sha256"]:
                raise ValueError("Refusing to remove a locally modified FASTA at " + old)
            changes[old] = None
    return changes


def sync_export(root, genus, bundle, previous=None, *, check_only=False):
    """Install or recover a local export under the candidate transaction lock."""
    root = Path(root)

    def read(name):
        path = root / name
        if any(part.is_symlink() for part in (path, *path.parents)):
            raise ValueError("Candidate FASTA cannot use a symbolic link")
        return path.read_bytes() if path.exists() else None

    changes = export_changes(genus, bundle["state"], bundle["files"]["representatives.fasta"], previous, read)
    if not check_only:
        for name, data in changes.items():
            if data is None:
                (root / name).unlink()
                sync_directory(root / "candidates")
            else:
                atomic_bytes(root / name, data)
