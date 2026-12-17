"""Read a versioned curation decision. All clustering stays in representatives."""
import csv
from dataclasses import dataclass
import hashlib
import io
import json
from pathlib import Path

from .acquisition import require
from .core import digest
from .metadata import fields
from .registry import json_bytes, parse


def fasta_bytes(records):
    return b"".join(f">{h}\n{s}\n".encode("ascii") for h, s in records.values())


def sha(data):
    return hashlib.sha256(data).hexdigest()


@dataclass
class Review:
    path: Path
    checksum: str
    plan: dict
    protected: dict
    scores: dict | None

    def verify(self, final):
        require(digest(self.path) == self.checksum, "Review changed during clustering")
        if self.scores is not None:
            require(
                digest(self.path.with_name("coverage.tsv")) == self.plan["coverage_sha256"],
                "Coverage changed during clustering",
            )
        if "representatives_sha256" in self.plan:
            require(
                sha(fasta_bytes(final)) == self.plan["representatives_sha256"],
                "Representatives differ from the reviewed candidate",
            )


def read_coverage(data, current, protected, flagged):
    rows = csv.reader(io.StringIO(data.decode("utf-8")), delimiter="\t", strict=True)
    require(
        next(rows, None) == ["accession", "previous_at_91", "identity_percent"],
        "Invalid coverage columns",
    )
    scores = {}
    for acc, ref, percent in rows:
        require(
            acc in current and acc not in protected and acc not in scores and acc not in flagged,
            "Invalid candidate in reviewed coverage - " + acc,
        )
        if ref:
            require(
                ref in protected
                and fields(current[acc][0])["SPECIES"] == fields(protected[ref][0])["SPECIES"]
                and 91 <= float(percent) <= 100,
                "Invalid historical coverage - " + acc,
            )
            scores[acc] = (float(percent) / 100, ref)
        else:
            require(not percent, "Unexpected identity for an uncovered candidate")
            scores[acc] = (0.0, "")
    return scores


def load_review(repo, genus, release, prior_hash, current, old, conflicts):
    folder = repo.root / "config" / "representatives" / genus / release
    if not folder.exists():
        return None
    path = folder / "review.json"
    raw = path.read_bytes()
    plan = json.loads(raw)
    require(
        isinstance(plan, dict)
        and plan.get("schema") == "scanellome-review-v1"
        and plan.get("status") == "review_only"
        and plan.get("genus") == genus
        and plan.get("version") == release,
        "Invalid representative review for this genus/version",
    )
    require(prior_hash == plan["previous_sha256"], "Previous FASTA differs from review")
    require(sha(fasta_bytes(current)) == plan["all_sha256"], "ALL differs from review")
    require(repo.history.name == "accessions.tsv", "Review requires the TSV registry")
    raw_registry = repo.history.read_bytes()
    require(
        (repo.src / "accessions.json").read_bytes() == json_bytes(raw_registry),
        "Derived registry JSON is stale",
    )
    registry = parse(raw_registry)
    removed = plan["remove_previous"]
    flagged = plan["flagged_all_only"]
    promote = plan["protect_from_all"]
    require(
        isinstance(removed, dict) and isinstance(flagged, dict)
        and isinstance(promote, list) and len(set(promote)) == len(promote),
        "Invalid review decisions",
    )
    require(
        set(conflicts) == removed.keys() | flagged.keys()
        and removed.keys() <= old.keys() - current.keys()
        and flagged.keys() <= current.keys() - old.keys()
        and set(promote) <= current.keys() - old.keys() - flagged.keys(),
        "Exclusions differ from the reviewed set",
    )
    withdrawn = plan.get("withdrawn_candidates", {})
    require(
        isinstance(withdrawn, dict) and not (withdrawn.keys() & (old.keys() | current.keys())),
        "Withdrawn candidates must be absent from both inputs",
    )
    for acc, reason in {**removed, **flagged, **withdrawn}.items():
        row = registry[acc]
        require(
            row.status == "excluded" and row.reason == reason
            and row.in_history and row.in_database == (acc in flagged),
            "Registry decision differs from review - " + acc,
        )
    for acc in current.keys() - flagged.keys():
        row = registry[acc]
        require(row.status == "integrated" and row.in_database, "Unverified record - " + acc)
    protected = {a: r for a, r in old.items() if a not in removed}
    protected.update((a, current[a]) for a in promote)
    require(
        sha(fasta_bytes(protected)) == plan["protected_sha256"],
        "Protected representatives differ from review",
    )
    scores = None
    if "coverage_sha256" in plan:
        data = (folder / "coverage.tsv").read_bytes()
        require(sha(data) == plan["coverage_sha256"], "Coverage differs from review")
        scores = read_coverage(data, current, protected, flagged)
        require(len(scores) == plan["candidate_count"], "Incomplete reviewed coverage")
    return Review(path, sha(raw), plan, protected, scores)
