import json

import pytest

from scanellome_db import candidate_annotations as annotations
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import json_bytes, load_candidate
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.registry import parse
from scanellome_db.review_batch_verify import verify_batch, verify_members
from test_candidate_annotations import prepared, request as annotate
from test_review_removal import GENUS, decision, quality_repo, submit


def files(repo):
    return {str(p.relative_to(repo.root)) for p in repo.src.rglob("*") if p.is_file()}


def test_verify_mixed_batch_preserves_omitted_rep_and_replays_each_exclusion(quality_repo, tmp_path):
    repo, original = quality_repo
    before = parse(repo.history.read_bytes())
    paths = files(repo)
    rep = "XY123452"
    decisions = [
        dict(action="accept_review", monitor=True, review_id=decision(original, rep)["review_id"]),
        *(dict(action="exclude", species="", review_id=decision(original, acc)["review_id"])
          for acc in ("XY123451", "XY123453")),
    ]
    request = dict(action="review_batch", request_id="a" * 32, actor="curator",
                   expected_state_sha256=original["state_sha256"], confirm_representatives=[rep],
                   decisions=decisions)
    submit(repo, tmp_path / "mixed", request)
    current = load_candidate(repo, GENUS)
    after = parse(repo.history.read_bytes())
    verify_batch(repo, original, current, request, before, after, paths, [])
    assert current["files"]["representatives.fasta"] == original["files"]["representatives.fasta"]
    review = json.loads(current["files"]["review.json"])
    assert rep in review.pop("monitored")
    with pytest.raises(ValueError):
        verify_batch(repo, original, current, request, before, after | {"XY123453": before["XY123453"]}, paths, [])
    with pytest.raises(ValueError):
        verify_batch(repo, original, current, request | {"decisions": decisions[:2]}, before, after, paths, [])
    current["files"]["review.json"] = json_bytes(review)
    with pytest.raises(ValueError):
        verify_batch(repo, original, current, request, before, after, paths, [])


def test_member_check_preserves_omitted_representative_and_rejects_unrelated_changes(quality_repo, tmp_path):
    repo, before = quality_repo
    acc = "XY123452"
    source, = repo.src.glob("db_*/*/" + acc + ".*")
    (_, sequence), = read_fasta(source)
    accepted = {acc: (sequence, None, None)}
    verify_members(repo, before, before, accepted, set(), files(repo), [])
    submit(repo, tmp_path / "remove", decision(before, acc))
    after = load_candidate(repo, GENUS)
    verify_members(repo, before, after, {}, {acc}, files(repo), [])
    with pytest.raises(ValueError):
        verify_members(repo, before, after, accepted, set(), files(repo), [])
    with pytest.raises(ValueError):
        verify_members(repo, before, after, {}, {"XY123451"}, files(repo), [])
    with pytest.raises(ValueError):
        verify_members(repo, before, after, {}, {acc}, files(repo), [str(source.relative_to(repo.root))])
    after["state"]["counts"]["eligible_sequences"] += 1
    with pytest.raises(ValueError):
        verify_members(repo, before, after, {}, {acc}, files(repo), [])


def test_member_check_only_applies_known_annotations_to_new_members(prepared, tmp_path):
    repo, rep, sequence = prepared
    genus = "Hetorquevirus"
    annotate(repo, rep)
    annotations.apply_requests(repo, tmp_path / "apply")
    before = load_candidate(repo, genus)
    paths = files(repo)
    species = genus + "-hominid1"
    path = repo.src / f"db_{genus}-NA/{species}/XY123457.fasta"
    write_fasta(path, [("XY123457", sequence)])
    candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    after = load_candidate(repo, genus)
    accepted = {"XY123457": (sequence, "Homo_sapiens", species)}
    changed = [str(path.relative_to(repo.root))]
    verify_members(repo, before, after, accepted, set(), paths, changed)
    with pytest.raises(ValueError):
        verify_members(repo, before, after, accepted, set(), paths, [])
    for name, transform in [
        ("members.json", lambda d: d[rep].update(status="review")),
        ("annotations.json", lambda d: d["rules"][rep].update(value="J9")),
        ("annotations.json", lambda d: d["applied"].pop("XY123457")),
        ("tree_snapshot.json", lambda d: d.update(omitted_records=[{"accession": rep}])),
    ]:
        data = json.loads(after["files"][name])
        transform(data)
        modified = after | {"files": {**after["files"], name: json_bytes(data)}}
        with pytest.raises(ValueError):
            verify_members(repo, before, modified, accepted, set(), paths, changed)
