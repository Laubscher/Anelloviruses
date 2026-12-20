import json

import pytest

from scanellome_db.candidate_review import _restored_omissions
from scanellome_db.candidate_state import load_candidate
from scanellome_db.registry import parse
from test_review_removal import GENUS, decision, quality_repo, submit

REP = "XY123452"
OTHER = "XY123451"
NEW = "XY123453"


def batch(bundle):
    return dict(action="review_batch", actor="curator", request_id="a" * 32,
                expected_state_sha256=bundle["state_sha256"], confirm_representatives=[REP],
                decisions=[dict(action="accept_review", review_id=decision(bundle, REP)["review_id"], monitor=True),
                           dict(action="exclude", review_id=decision(bundle, OTHER)["review_id"], species="")])


def snapshot(repo):
    paths = [repo.history, repo.src / "accessions.json", *repo.src.glob("db_*/*/*.fasta"),
             *repo.fasta.glob("*.fasta")]
    return load_candidate(repo, GENUS), {p: p.read_bytes() for p in paths}


@pytest.mark.parametrize("error", ["stale", "duplicate", "unconfirmed", "wrong_rep", "unknown", "malformed",
                                    "extra", "missing_host", "invalid_host", "stale_source"])
def test_invalid_decision_cancels_the_whole_batch(quality_repo, tmp_path, error):
    repo, initial = quality_repo
    request = batch(initial)
    approve, exclude = request["decisions"]
    if error == "stale":
        request["expected_state_sha256"] = "0" * 64
    elif error == "duplicate":
        exclude["review_id"] = approve["review_id"]
    elif error == "unconfirmed":
        request.pop("confirm_representatives")
    elif error == "wrong_rep":
        request["confirm_representatives"] = [OTHER]
    elif error == "unknown":
        exclude["review_id"] = "0" * 64
    elif error == "malformed":
        approve["monitor"] = "True"
    elif error == "extra":
        exclude["actor"] = "other"
    elif error in {"missing_host", "invalid_host"}:
        item = dict(action="accept_review", review_id=decision(initial, NEW)["review_id"])
        if error == "invalid_host":
            item["host"] = "Unknown_name"
        request["decisions"].append(item)
    else:
        path, = repo.src.glob(f"db_*/*/{OTHER}.fasta")
        path.write_bytes(path.read_bytes() + b"A\n")
    before = snapshot(repo)
    with pytest.raises(ValueError):
        submit(repo, tmp_path / "invalid", request)
    assert snapshot(repo) == before


def test_final_check_failure_rolls_back_approval_files_exclusions_and_watch(quality_repo, tmp_path, monkeypatch):
    repo, initial = quality_repo
    request = batch(initial)
    request["decisions"].append(dict(action="accept_review", review_id=decision(initial, NEW)["review_id"],
                                     host="Pan_troglodytes"))
    new_path = repo.src / f"db_{GENUS}-A/{GENUS}-hominid1/{NEW}.Pt.fasta"
    monkeypatch.setattr("scanellome_db.review_validation._targets", lambda *args: {NEW: new_path})
    before = snapshot(repo)

    def fail(*_):
        current = load_candidate(repo, GENUS)
        assert current["state"]["generation"] == initial["state"]["generation"] + 1
        assert new_path.is_file() and parse(repo.history.read_bytes())[OTHER].status == "excluded"
        assert REP in json.loads(current["files"]["review.json"])["monitored"]
        raise ValueError("Final verification failed")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="Final verification failed"):
        submit(repo, tmp_path / "rollback", request)
    assert snapshot(repo) == before


def test_withdraw_and_restore_monitored_representative_omitted_from_tree(quality_repo, tmp_path):
    repo, initial = quality_repo
    submit(repo, tmp_path / "watch", batch(initial))
    watched = load_candidate(repo, GENUS)
    saved = json.loads(watched["files"]["review.json"])["monitored"][REP]
    assert REP.encode() not in watched["files"]["all_sequences.fasta"]
    assert REP.encode() in watched["files"]["representatives.fasta"]
    before_registry = repo.history.read_bytes()
    command = dict(actor="curator", accessions=[REP])
    submit(repo, tmp_path / "withdraw", dict(command, action="withdraw", expected_state_sha256=watched["state_sha256"]))
    removed = load_candidate(repo, GENUS)
    assert parse(repo.history.read_bytes())[REP].source.split("|").count("candidate_review") == 1
    review = json.loads(removed["files"]["review.json"])
    assert REP not in review.get("monitored", {}) and review["withdrawn"][REP]["monitor"] == saved
    assert REP.encode() not in removed["files"]["representatives.fasta"]
    submit(repo, tmp_path / "restore", dict(command, action="restore", expected_state_sha256=removed["state_sha256"]))
    restored = load_candidate(repo, GENUS)
    review = json.loads(restored["files"]["review.json"])
    assert REP not in review["withdrawn"] and review["monitored"][REP] == saved
    assert repo.history.read_bytes() == before_registry
    for name in ("representatives.fasta", "all_sequences.fasta", "tree_snapshot.json", "members.json"):
        assert restored["files"][name] == watched["files"][name]


def test_no_restore_exception_for_an_unconfirmed_or_changed_omission(quality_repo, tmp_path):
    repo, initial = quality_repo
    submit(repo, tmp_path / "watch", batch(initial))
    files = load_candidate(repo, GENUS)["files"]
    members = json.loads(files["members.json"])
    review = json.loads(files["review.json"])
    watch = review["monitored"][REP]
    for altered in (review | {"monitored": {}}, review | {"withdrawn": {REP: {}}},
                    review | {"monitored": {REP: dict(watch, sequence_sha256="0" * 64)}}):
        assert not list(_restored_omissions(files, members, altered))
    for member in (dict(members[REP], representative=OTHER), dict(members[REP], sequence_sha256="0" * 64)):
        assert not list(_restored_omissions(files, members | {REP: member}, review))
    review["records"][watch["review_id"]]["status"] = "open"
    assert not list(_restored_omissions(files, members, review))


@pytest.mark.parametrize("as_batch", [True, False])
def test_validate_again_stops_monitoring_without_altering_exports(quality_repo, tmp_path, as_batch):
    repo, initial = quality_repo
    request = batch(initial)
    submit(repo, tmp_path / "watch", request)
    watched = load_candidate(repo, GENUS)
    review = json.loads(watched["files"]["review.json"])
    key = review["monitored"][REP]["review_id"]
    next_request = dict(request_id="b" * 32, actor="curator", expected_state_sha256=watched["state_sha256"])
    item = dict(action="accept_review", review_id=key)
    if as_batch:
        next_request.update(action="review_batch", decisions=[item], confirm_representatives=[REP])
    else:
        next_request.update(item)
    submit(repo, tmp_path / "finish", next_request)
    current = load_candidate(repo, GENUS)
    review = json.loads(current["files"]["review.json"])
    assert REP not in review.get("monitored", {})
    assert review["records"][key]["status"] == "validated"
    assert parse(repo.history.read_bytes())[REP].reason == "review_accepted"
    for name in ("representatives.fasta", "all_sequences.fasta", "tree_snapshot.json", "members.json"):
        assert current["files"][name] == watched["files"][name]
