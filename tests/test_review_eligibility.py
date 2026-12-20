"""Keep Review controls and the single and batch decision paths in sync."""

import pytest

from scanellome_db.candidate_state import json_bytes, load_candidate, observe_review, sha
from scanellome_db.review_edit import eligible_corrections
from scanellome_db.review_validation import eligible_validations
from test_review_decisions import REP, batch, snapshot
from test_review_reasons import ACC, GENUS, QC, bundle, sample
from test_review_removal import GENUS as ALPHA, quality_repo, submit


@pytest.mark.parametrize("as_batch", [False, True])
def test_cannot_renew_a_watch_without_new_alternatives(quality_repo, tmp_path, as_batch):
    repo, initial = quality_repo
    request = batch(initial)
    submit(repo, tmp_path / "watch", request)
    watched = load_candidate(repo, ALPHA)
    next_request = dict(request_id="b" * 32, actor="curator", expected_state_sha256=watched["state_sha256"])
    item = request["decisions"][0]
    if as_batch:
        next_request.update(action="review_batch", decisions=[item], confirm_representatives=[REP])
    else:
        next_request.update(item)
    before = snapshot(repo)
    with pytest.raises(ValueError, match="already monitored"):
        submit(repo, tmp_path / "repeat", next_request)
    assert snapshot(repo) == before


def test_validation_requires_the_recheck_evidence_before_offering_approval():
    key, review, files = sample("ready_for_validation", status="review")
    record = review["records"][key]
    decision = dict(request_id="a" * 32, action="recheck", review_ids=[key])
    record["recheck"] = dict(species=GENUS + "-homini1", request_id=decision["request_id"],
                             sequence_sha256=record["sequence_sha256"])
    record["origins"].append(sha(json_bytes(decision)))
    review["decisions"] = [decision]
    assert eligible_validations(GENUS, bundle(review, files)) == {key: ACC}
    review["decisions"] = []
    assert not eligible_validations(GENUS, bundle(review, files))


@pytest.mark.parametrize("eligible", [eligible_validations, eligible_corrections])
def test_host_checks_read_samples_once_and_isolate_bad_headers(eligible, monkeypatch):
    from scanellome_db import review_edit

    key, review, files = sample(QC, status="review")
    other = "XY123459"
    extra = observe_review(review, files, accession=other, sequence="CCC", reasons=[QC],
                           header=other, origin="new")
    review["records"][extra]["registry_status_at_hold"] = "review"
    files["samples.json"] = json_bytes({acc + ".1": dict(source_host="Human", country="NA", collection_date="NA")
                                        for acc in (ACC, other)})
    original = review_edit.validate_samples
    reads = []

    def counted(samples):
        reads.append(True)
        return original(samples)

    monkeypatch.setattr(review_edit, "validate_samples", counted)
    assert eligible(GENUS, bundle(review, files)) == {key: ACC, extra: other}
    assert len(reads) == 1
    review["records"][key]["headers"] = [other + ",HOST=Homo_sapiens"]
    assert eligible(GENUS, bundle(review, files)) == {extra: other}
    stale = bundle(review, files)
    stale["files"]["samples.json"] += b" "
    assert not eligible(GENUS, stale)


def test_review_reuses_only_checked_exclusions_within_one_snapshot(monkeypatch):
    from scanellome_db import review_removal
    from scanellome_db.review_edit import ReviewLookup

    key, review, files = sample(QC, status="review")
    source = bundle(review, files)
    lookup = ReviewLookup(source)
    scan = review_removal.eligible_removals
    scans = []

    def counted(*args):
        scans.append(True)
        return scan(*args)

    monkeypatch.setattr(review_removal, "eligible_removals", counted)
    assert not lookup.removals(ALPHA)
    lookup.removals(GENUS).clear()
    assert eligible_validations(GENUS, source, lookup) == {key: ACC}
    assert eligible_corrections(GENUS, source, allow_missing_host=True, lookup=lookup) == {key: ACC}
    assert len(scans) == 1
    source["files"]["all_sequences.fasta"] += b" "
    assert not ReviewLookup(source).removals(GENUS)
    assert len(scans) == 2
