"""Candidate-scoped visibility for pending tips, independent of the review ledger."""

import json
from pathlib import Path
import re

from .candidate_actions import ignored_accessions
from .candidate_state import load_candidate
from .config import GENERA, GROUPS
from .no_hit import review_sets
from .publication import Publisher, read_fasta
from .repository import Repository


def _path(genus, version):
    if genus not in GROUPS or not re.fullmatch(r"20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?", version):
        raise ValueError("Invalid ignored review scope")
    return f".github/requests/review-ignored/{genus}/{version}.json"


def _ignored(genus, version, *, repo=None, source=None, ref=None):
    name = _path(genus, version)
    if source is not None:
        raw = source.blob(ref, name)
    elif repo is not None:
        path = (repo.root if isinstance(repo, Repository) else Path(repo)) / name
        if any(p.is_symlink() for p in (path, *path.parents)):
            raise ValueError("Unexpected link in ignored reviews")
        if not path.exists():
            return frozenset()
        if not path.is_file() or path.stat().st_size > 1024 * 1024:
            raise ValueError("Invalid ignored review file")
        raw = path.read_bytes()
    else:
        return frozenset()
    if raw is None:
        return frozenset()
    if len(raw) > 1024 * 1024:
        raise ValueError("Ignored review list exceeds the candidate limit")
    return frozenset(ignored_accessions(json.loads(raw), genus, version))


def _effective(genus, bundle, ignored):
    if not ignored:
        return frozenset()
    data = bundle["files"]["all_sequences.fasta"]
    retained = read_fasta(data, genus) if data.strip() else {}
    single, multiple = review_sets(genus, bundle, retained)
    return ignored.intersection(single.keys() | multiple.keys())


def committed_ignores(service, ref, genus, bundle):
    """Pin tree membership to the exact Git revision used to publish the snapshot."""
    if genus not in GROUPS or "all_sequences.fasta" not in bundle["files"]:
        return frozenset()
    version = bundle["state"]["target_version"]
    return _effective(genus, bundle, _ignored(genus, version, source=service, ref=ref))


def tree_review_sets(genus, bundle, existing, *, repo=None):
    """Keep retained sequences and review history intact. Filter pending additions only."""
    single, multiple = review_sets(genus, bundle, existing)
    if not single and not multiple:
        return single, multiple
    ignored = bundle.get("tree_ignored")
    if ignored is None:
        version = bundle["state"]["target_version"]
        ignored = _ignored(genus, version, repo=repo)
    return ({k: v for k, v in single.items() if k not in ignored},
            {k: v for k, v in multiple.items() if k not in ignored})


def changed_genera(repo, before):
    """Plan a rebuild only if a shared Ignore or Restore changes a displayed tip."""
    if not re.fullmatch("[0-9a-f]{40}", before) or before == "0" * 40:
        raise ValueError("Expected the previous dev revision")
    service = Publisher(repo)
    changed = service.git("diff", "--no-renames", "--name-only", "-z", before, "HEAD", "--",
                          ".github/requests/review-ignored").decode().split("\0")
    result = []
    for alias, genus in GENERA.items():
        if genus not in GROUPS or not any(p.startswith(f".github/requests/review-ignored/{genus}/") for p in changed):
            continue
        bundle = load_candidate(repo, genus)
        if not bundle or "all_sequences.fasta" not in bundle["files"]:
            continue
        version = bundle["state"]["target_version"]
        if _path(genus, version) not in changed:
            continue
        old = _ignored(genus, version, source=service, ref=before)
        new = _ignored(genus, version, source=service, ref="HEAD")
        if _effective(genus, bundle, old ^ new):
            result.append(alias)
    return result
