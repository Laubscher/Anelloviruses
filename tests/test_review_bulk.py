import json

import pytest

from scanellome_db.candidate_state import load_candidate
from scanellome_db.registry import parse
from scanellome_db.review_removal import eligible_removals, validate_review_ids
from test_review_removal import GENUS, decision, quality_repo, submit


def batch(bundle, *accessions):
    first, *others = accessions or ("XY123451", "XY123453")
    request = decision(bundle, first)
    keys = [request.pop("review_id"), *(decision(bundle, a)["review_id"] for a in others)]
    return dict(request, review_ids=keys)


def snapshot(repo):
    return (repo.history.read_bytes(), (repo.src / "accessions.json").read_bytes(),
            load_candidate(repo, GENUS)["files"])


def test_batch_validates_distinct_review_ids():
    keys = [f"{i:064x}" for i in range(100)]
    request = dict(action="exclude", species="", review_ids=keys)
    assert validate_review_ids(request) == keys
    for malformed in ([], keys[:1], keys + ["e"*64], keys[0], [keys[1], keys[1]],
                      [keys[0], "A"*64], [keys[0], "e"*63], [keys[0], {}], None):
        with pytest.raises(ValueError):
            validate_review_ids(dict(request, review_ids=malformed))


def test_batch_records_one_decision_and_one_generation(quality_repo, tmp_path):
    repo, before = quality_repo
    request = batch(before)
    saved = {p: p.read_bytes() for p in [*repo.fasta.glob("*.fasta"), *repo.src.glob("db_*/*/*.fasta")]}
    previous = parse(repo.history.read_bytes())
    result = submit(repo, tmp_path / "remove", request)
    assert result["status"] == "ready" and len(result["exports"]) == 1
    after = load_candidate(repo, GENUS)
    assert after["state"]["generation"] == before["state"]["generation"] + 1
    assert after["state"]["parent_state_sha256"] == before["state_sha256"]
    assert all(p.read_bytes() == raw for p, raw in saved.items())
    assert all(after["files"][name] == raw for name, raw in before["files"].items()
               if name.startswith("sequences/") or name == "representatives.fasta")
    registry = parse(repo.history.read_bytes())
    assert {acc for acc in registry if registry[acc] != previous[acc]} == {"XY123451", "XY123453"}
    review = json.loads(after["files"]["review.json"])
    assert review["decisions"] == [request]
    assert set(eligible_removals(GENUS, after).values()) == {"XY123452"}
    for row in review["records"].values():
        acc = row["accession"]
        if acc == "XY123452":
            assert row["status"] == "open"
            continue
        assert registry[acc].status == "excluded" and registry[acc].reason == "manual_exclusion"
        assert registry[acc].in_database == previous[acc].in_database
        assert row["status"] == "rejected"
        assert row["resolution"]["request_id"] == request["request_id"]
        assert row["resolution"]["review_id"] == decision(before, acc)["review_id"]
    saved = snapshot(repo)
    with pytest.raises(ValueError, match="Candidate changed"):
        submit(repo, tmp_path / "stale", request)
    with pytest.raises(ValueError, match="already applied"):
        submit(repo, tmp_path / "replay", dict(request, expected_state_sha256=after["state_sha256"]))
    assert snapshot(repo) == saved


def test_batch_fails_closed(quality_repo, tmp_path):
    repo, bundle = quality_repo
    request = batch(bundle)
    first = request["review_ids"][0]
    saved = snapshot(repo)
    for i, edit in enumerate([
        dict(review_ids=[first, "e"*64]), dict(review_id=first), dict(accessions=["XY123451"]),
        dict(species="other"), dict(action="release"), dict(action="withdraw"), dict(actor=""),
        dict(request_id=""), dict(genus="Betatorquevirus"), dict(expected_state_sha256="0"*64),
        batch(bundle, "XY123451", "XY123452"),
    ]):
        with pytest.raises(ValueError):
            submit(repo, tmp_path / f"invalid-{i}", request | edit)
        assert snapshot(repo) == saved
    source, = repo.src.glob("db_*/*/XY123451.fasta")
    source.write_bytes(source.read_bytes() + b"A\n")
    with pytest.raises(ValueError, match="has changed"):
        submit(repo, tmp_path / "changed", batch(bundle, "XY123453", "XY123451"))
    assert snapshot(repo) == saved


def test_batch_rolls_back_on_failed_verification(quality_repo, tmp_path, monkeypatch):
    repo, bundle = quality_repo
    saved = snapshot(repo)

    def fail(*args):
        assert load_candidate(repo, GENUS)["state"]["generation"] == bundle["state"]["generation"] + 1
        raise ValueError("final check failed")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="final check failed"):
        submit(repo, tmp_path / "rollback", batch(bundle))
    assert snapshot(repo) == saved
