"""Read the accession set at publication without using candidate edits."""

from hashlib import sha256
from pathlib import PurePosixPath
import re

from ..candidate_actions import git
from ..config import GENERA
from ..core import accession
from ..metadata import individual_accession


def published_accessions(repo, genus, descriptor, ref):
    """Return published accession IDs, or None if the historical baseline is unavailable."""
    digest = descriptor.get("published_fasta_sha256") if isinstance(descriptor, dict) else None
    if (genus not in GENERA.values() or not isinstance(ref, str) or not re.fullmatch("[a-f0-9]{40}", ref)
            or not isinstance(digest, str) or not re.fullmatch("[a-f0-9]{64}", digest)):
        return None
    try:
        if git(repo, "rev-parse", "--is-shallow-repository").strip() != b"false":
            return None
        releases = {}
        for path in git(repo, "ls-tree", "-rz", "--name-only", ref, "--", "FASTA").split(b"\0"):
            match = re.fullmatch(rf"FASTA/{genus}_(20[0-9]{{2}})\.([1-9][0-9]*)\.fasta", path.decode())
            if match:
                releases[int(match[1]), int(match[2])] = match[0]
        if not releases:
            return None
        path = releases[max(releases)]
        published = git(repo, "show", ref + ":" + path)
        if sha256(published).hexdigest() != digest:
            return None
        reps = {accession(line) for line in published.decode("utf-8-sig").splitlines() if line.startswith(">")}
        if not reps or reps != set(descriptor.get("published_representatives", reps)):
            return None
        created = git(repo, "log", "-1", "--no-renames", "--diff-filter=A", "--format=%H", ref, "--", path).strip()
        if not created:
            return None
        pattern = re.compile(rf"src/db_{genus}(?:-[^/]+)?/[^/]+/([A-Za-z0-9_]+)(?:\.[^/]+)?\.fasta")
        baseline = set()
        for entry in git(repo, "ls-tree", "-rz", created.decode(), "--", "src").split(b"\0"):
            if entry.startswith(b"100"):
                match = pattern.fullmatch(entry.partition(b"\t")[2].decode())
                if match:
                    baseline.add(individual_accession(genus, PurePosixPath(match[0])))
        return baseline | reps if baseline else None
    except (OSError, RuntimeError, ValueError, TypeError):
        return None


def mark_new_accessions(record, baseline):
    info = record["json"]["meta"].setdefault("scanellome", {})
    info.pop("new_accessions", None)
    if baseline is not None and info.get("lifecycle") == "candidate":
        info["new_accessions"] = sorted(
            key for key in record["proposed_metadata"] if key.partition(".")[0] not in baseline
        )


def mark_from_export(record, root):
    from .sample_info import mark_exemplars

    mark_exemplars(record, root)
    provenance = record["provenance"]
    snapshot = provenance.get("candidate_tree")
    baseline = published_accessions(root, record["name"], snapshot, provenance.get("revision"))
    mark_new_accessions(record, baseline)
