"""Resolve paths relative to the repository root."""

from dataclasses import dataclass
from pathlib import Path
import hashlib
import os
import subprocess
from .config import reference_decisions_path
from .registry import history_path


@dataclass(frozen=True)
class Repository:
    root: Path

    def __post_init__(self):
        root = Path(self.root).resolve()
        if not history_path(root / "src").is_file():
            raise ValueError(f"Missing accession history in repository root {root}")
        object.__setattr__(self, "root", root)

    @property
    def src(self):
        return self.root / "src"

    @property
    def fasta(self):
        return self.root / "FASTA"

    @property
    def curation(self):
        if self.history.name == "accessions.tsv":
            return self.history
        return self.root / "config/curation.tsv"

    @property
    def history(self):
        return history_path(self.src)

    def revision(self):
        try:
            return subprocess.check_output(
                ["git", "rev-parse", "HEAD"],
                cwd=self.root,
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
        except (OSError, subprocess.CalledProcessError):
            return None

    def metadata_fingerprint(self, *, include_annotations=True):
        """Include annotations and manual curation decisions in the fingerprint."""
        paths = list(self.fasta.glob("*.fasta"))
        paths += list((self.root / "CSV").glob("*.csv"))
        if include_annotations:
            paths += list((self.root / "candidates").glob("*/annotations.json"))
        paths.append(self.src / "lookUpTable/HOST.csv")
        from .ictv_representatives import POLICY
        policy = self.root / POLICY
        if policy.exists() or policy.is_symlink():
            paths.append(policy)
        paths.extend(sorted((self.root / "config/external_orf1").glob("*")))
        sources = self.root / "config/unclassified_sources.tsv"
        if sources.exists() or sources.is_symlink():
            paths.append(sources)
        tree = self.root / "config/family_taxonomy.nwk"
        if tree.exists() or tree.is_symlink():
            paths.append(tree)
        starts = self.root / "config/alternative_starts.tsv"
        if starts.exists() or starts.is_symlink():
            paths.append(starts)
        decisions = reference_decisions_path(self.root)
        if decisions is not None:
            paths.append(decisions)
        if self.curation != self.history:
            paths.append(self.curation)
        h = hashlib.sha256()
        for p in sorted(paths):
            if p.is_symlink():
                raise ValueError(f"Unexpected symlink - {p}")
            h.update(str(p.relative_to(self.root)).encode() + b"\0")
            h.update(
                hashlib.sha256(p.read_bytes()).digest() if p.exists() else b"absent"
            )
        return h.hexdigest()

    def output(self, path):
        path = Path(path).absolute()
        resolved = path.resolve()
        if resolved == self.root or resolved == self.src or resolved == self.fasta:
            raise ValueError("Choose a new subdirectory for the results")
        if any(
            p.name.startswith("db_") or p.name in {"lookUpTable", "AC_list", ".git"}
            for p in (resolved, *resolved.parents)
        ):
            raise ValueError("Save results outside the reference directories")
        if os.path.lexists(path):
            raise ValueError(f"Output path already exists - {path}")
        return resolved
