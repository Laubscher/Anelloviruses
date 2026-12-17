"""Review plans are scoped to one genus, release and source snapshot."""
import json

import pytest

from scanellome_db.registry import Entry, encode, json_bytes
from scanellome_db.representative_review import fasta_bytes, load_review, sha


@pytest.fixture
def reviewed(repo):
    genus = "Hetorquevirus"

    def record(acc):
        return (
            f"{acc},GENUS={genus},GROUP=n/a,SPECIES={genus}_test,"
            "GENOTYPE=n/a,HOST=test,ICTV=False",
            "ACGT",
        )

    old = {acc: record(acc) for acc in ("AC000001", "AC000002")}
    current = {acc: record(acc) for acc in ("AC000001", "AC000003", "AC000004")}
    registry = {a: Entry("integrated", "present", True, True, "test") for a in current}
    registry["AC000002"] = Entry("excluded", "invalid_orf", False, True, "test")
    registry["AC000004"] = Entry("excluded", "patent", True, True, "test")
    data = encode(registry)
    (repo.src / "accessions.tsv").write_bytes(data)
    (repo.src / "accessions.json").write_bytes(json_bytes(data))

    folder = repo.root / "config" / "representatives" / genus / "2026.1"
    folder.mkdir(parents=True)
    coverage = b"accession\tprevious_at_91\tidentity_percent\nAC000003\tAC000001\t91\n"
    (folder / "coverage.tsv").write_bytes(coverage)
    previous = sha(fasta_bytes(old))
    plan = dict(
        schema="scanellome-review-v1", status="review_only", genus=genus,
        version="2026.1", previous_sha256=previous, all_sha256=sha(fasta_bytes(current)),
        remove_previous={"AC000002": "invalid_orf"}, flagged_all_only={"AC000004": "patent"},
        protect_from_all=[], protected_sha256=sha(fasta_bytes({"AC000001": old["AC000001"]})),
        coverage_sha256=sha(coverage), candidate_count=1,
    )
    args = (repo, genus, "2026.1", previous, current, old, {"AC000002", "AC000004"})
    (folder / "review.json").write_text(json.dumps(plan))
    return args, folder, plan


def test_review_scope_and_export_guard(reviewed):
    args, folder, plan = reviewed
    review = load_review(*args)
    assert set(review.protected) == {"AC000001"}
    assert review.scores == {"AC000003": (0.91, "AC000001")}
    assert load_review(*args[:2], "2026.2", *args[3:]) is None
    (folder / "coverage.tsv").write_bytes(b"changed")
    with pytest.raises(ValueError, match="Coverage"):
        review.verify(review.protected)


@pytest.mark.parametrize("change", [
    {"status": "published"},
    {"version": "2026.2"},
    {"remove_previous": {}},
    {"remove_previous": {"AC000002": "patent"}},
    {"protect_from_all": ["AC000004"]},
    {"candidate_count": 2},
    {"all_sha256": "invalid"},
])
def test_review_rejects_mismatched_decisions(reviewed, change):
    args, folder, plan = reviewed
    (folder / "review.json").write_text(json.dumps({**plan, **change}))
    with pytest.raises(ValueError):
        load_review(*args)


def test_review_rejects_outdated_registry(reviewed):
    args, _, _ = reviewed
    (args[0].src / "accessions.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="stale"):
        load_review(*args)


@pytest.mark.parametrize("row", [
    "AC000003\tAC000001\t90.99", "AC000003\tAC000002\t99", "AC000004\t\t",
    "AC000003\t\t91", "AC000003\t\t\nAC000003\t\t",
])
def test_review_rejects_invalid_coverage_even_with_matching_digest(reviewed, row):
    args, folder, plan = reviewed
    table = folder / "coverage.tsv"
    data = table.read_bytes().splitlines()[0] + b"\n" + row.encode() + b"\n"
    table.write_bytes(data)
    plan["coverage_sha256"] = sha(data)
    (folder / "review.json").write_text(json.dumps(plan))
    with pytest.raises(ValueError):
        load_review(*args)
