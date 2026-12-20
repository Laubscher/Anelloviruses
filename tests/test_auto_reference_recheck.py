"""Archived reference holds are reassessed, never approved by automation."""

import json

import pytest

from scanellome_db import auto_reference_recheck as auto, candidate_cycle as cycle, candidate_actions as actions
from scanellome_db.candidate_state import load_candidate
from scanellome_db.registry import parse
from scanellome_db.review_reasons import previous_reasons
from scanellome_db.review_validation import eligible_validations
from test_review_recheck import ACC, GENUS, KEY, QUERY, ledger, make_deferred, accept_request, submit


@pytest.fixture
def decisions(monkeypatch):
    accepted = {"REF1": {"decision": "informative", "sequence_sha256": "1" * 64}}
    monkeypatch.setattr(auto, "_accepted", lambda repo: accepted)
    return accepted


def refresh(repo, output, **options):
    result = cycle.candidate_cycle(repo, [GENUS], output, refresh_only=True, **options)
    assert result["status"] == "ready", result
    return load_candidate(repo, GENUS)


@pytest.mark.parametrize("reason", ["reference_review=REF1", "group_reference_review=REF1,REF2"])
def test_saved_orf_rechecked_once_then_requires_explicit_validation(repo, tmp_path, decisions, reason):
    before = make_deferred(repo, tmp_path / "start", reason)
    assert auto._changes(ledger(before), {}, ()) == {}
    first = refresh(repo, tmp_path / "first")
    assert first["state"]["generation"] == before["state"]["generation"] + 1
    assert eligible_validations(GENUS, first)[KEY] == ACC
    review = ledger(first)
    assert not review.get("decisions") and len(review["automatic_rechecks"]) == 1
    assert auto.verified_recheck(review, review["records"][KEY], KEY)
    for row in review["records"].values():
        assert row["status"] == "open" and row["reasons"] == ["ready_for_validation"]
        assert previous_reasons(row) == [reason]
    for name in ("members.json", "representatives.fasta", "all_sequences.fasta"):
        assert first["files"][name] == before["files"][name]
    assert not parse(repo.history.read_bytes())[ACC].in_database
    assert not list(repo.src.glob(f"db_*/*/{ACC}*.fasta"))
    assert refresh(repo, tmp_path / "repeat")["state_sha256"] == first["state_sha256"]
    submit(repo, tmp_path / "manual", accept_request(first))
    decisions.clear()
    after = refresh(repo, tmp_path / "next", version="2026.2")
    assert all(row["status"] == "validated" for row in ledger(after)["records"].values())
    assert parse(repo.history.read_bytes())[ACC].in_database


def test_expired_exception_rechecks_and_restores_active_hold(repo, tmp_path, decisions, monkeypatch):
    from scanellome_db import review_edit

    make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    first = refresh(repo, tmp_path / "first")
    decisions.clear()

    def blocked(repo, genus, queries, *args, recheck, **kwargs):
        assert queries[ACC][0] == QUERY
        recheck[ACC] = dict(species=genus + "-hominid1", reference="REF1")
        return set(), [(genus, ACC, "deferred", "reference_review=REF1")]

    monkeypatch.setattr(review_edit, "_check_records", blocked)
    after = refresh(repo, tmp_path / "expired")
    assert after["state"]["generation"] == first["state"]["generation"] + 1
    assert ledger(after)["records"][KEY]["reasons"] == ["reference_review=REF1"]
    assert KEY not in eligible_validations(GENUS, after)
    assert parse(repo.history.read_bytes())[ACC].status == "deferred"
    assert refresh(repo, tmp_path / "repeat")["state_sha256"] == after["state_sha256"]


def test_auto_recheck_rolls_back_on_assembly_failure(repo, tmp_path, decisions, monkeypatch):
    before = make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    original = repo.history.read_bytes(), (repo.src / "accessions.json").read_bytes()

    def fail(*args, **kwargs):
        raise ValueError("selection failed")

    monkeypatch.setattr(cycle, "build_representatives", fail)
    with pytest.raises(ValueError, match="Automatic reference recheck"):
        refresh(repo, tmp_path / "failed")
    assert (repo.history.read_bytes(), (repo.src / "accessions.json").read_bytes()) == original
    assert load_candidate(repo, GENUS) == before


def test_refresh_payload_restores_on_clean_checkout(repo, tmp_path, decisions, monkeypatch):
    from test_job_checkpoints import runner

    make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    actions.git(repo.root, "init", "-q", "-b", "dev")
    actions.git(repo.root, "add", ".")
    actions.git(repo.root, "-c", "user.name=Local", "-c", "user.email=test@example.invalid", "commit", "-qm", "initial")
    base = repo.revision()
    clean = tmp_path / "clean"
    actions.git(repo.root, "clone", "-q", "--local", str(repo.root), str(clean))
    output = tmp_path / "scanellome"
    monkeypatch.chdir(repo.root)
    for key, value in dict(GITHUB_SHA=base, GITHUB_RUN_ID="12", GITHUB_RUN_ATTEMPT="1", GITHUB_ACTOR="qa",
                           REQUEST_GENERA=GENUS, REQUEST_MODE="representatives", REQUEST_VERSION="2026.1",
                           REQUEST_THREADS="2", REQUEST_RECORDS="", REQUEST_SPECIES="", UPDATE_STAGE="",
                           RUNNER_TEMP=str(tmp_path), GITHUB_STEP_SUMMARY=str(tmp_path / "summary"),
                           GITHUB_OUTPUT=str(tmp_path / "output")).items():
        monkeypatch.setenv(key, value)
    runner.run()
    assert json.loads((output / "cycle.json").read_bytes())["exports"][0]["changed"]
    persisted = actions.finalize_candidates(clean, output, restore=True)
    assert persisted["source_sha"] != base
    assert eligible_validations(GENUS, load_candidate(clean, GENUS))[KEY] == ACC


def test_staged_update_rechecks_during_assembly_only(repo, tmp_path, decisions, monkeypatch):
    from scanellome_db import acquisition
    from test_partial_collection import Client

    initial = make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    client = Client({})
    monkeypatch.setattr(cycle, "collect", lambda repo, genera, out, **kw:
                        acquisition.collect(repo, genera, out, client=client))
    for stage, expected in (("prepare", "screened"), ("classify", "classified"), ("assemble", "ready")):
        result = cycle.candidate_cycle(repo, [GENUS], tmp_path / "work", ci_stage=stage, version="2026.1")
        assert result["status"] == expected
        if stage != "assemble":
            assert load_candidate(repo, GENUS) == initial
    assert client.requests == 0
    assert eligible_validations(GENUS, load_candidate(repo, GENUS))[KEY] == ACC


def test_multiple_reasons_require_all_other_checks(repo, tmp_path, decisions, monkeypatch):
    from scanellome_db import review_edit

    reason = "group_reference_review=REF1+missing_ictv_status"
    make_deferred(repo, tmp_path / "start", reason)

    def other_hold(repo, genus, queries, *args, recheck, **kwargs):
        recheck[ACC] = dict(species=genus + "-hominid1", reference="REF1")
        return set(), [(genus, ACC, "deferred", "missing_ictv_status")]

    monkeypatch.setattr(review_edit, "_check_records", other_hold)
    after = refresh(repo, tmp_path / "first")
    assert ledger(after)["records"][KEY]["reasons"] == ["missing_ictv_status"]
    assert KEY not in eligible_validations(GENUS, after)
    assert previous_reasons(ledger(after)["records"][KEY]) == ["group_reference_review=REF1"]
    assert parse(repo.history.read_bytes())[ACC].status == "deferred"


def test_ignored_reference_hold_waits_for_target_change(repo, tmp_path, decisions):
    before = make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    path = repo.root / ".github/requests/review-ignored" / GENUS / "2026.1.json"
    path.parent.mkdir(parents=True)
    data = json.dumps(dict(schema="scanellome-ignored-reviews-v1", genus=GENUS,
                           target_version="2026.1", ignored=[ACC]))
    path.write_text(data)
    assert refresh(repo, tmp_path / "same")["state_sha256"] == before["state_sha256"]
    later = refresh(repo, tmp_path / "next", version="2026.2")
    assert eligible_validations(GENUS, later)[KEY] == ACC and path.read_text() == data


def test_manual_rejection_is_final(repo, tmp_path, decisions):
    make_deferred(repo, tmp_path / "start", "reference_review=REF1")
    before = refresh(repo, tmp_path / "rechecked")
    request = dict(action="exclude", actor="curator", request_id="e" * 32,
                   review_id=KEY, species="", expected_state_sha256=before["state_sha256"])
    submit(repo, tmp_path / "manual", request)
    rejected = ledger(load_candidate(repo, GENUS))
    decisions.clear()
    after = refresh(repo, tmp_path / "later", version="2026.2")
    assert ledger(after) == rejected
    assert all(row["status"] == "rejected" for row in rejected["records"].values())
    assert parse(repo.history.read_bytes())[ACC].status == "excluded"
