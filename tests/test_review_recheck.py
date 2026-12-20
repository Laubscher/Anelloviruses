import json
import shutil

import pytest

from scanellome_db.candidate_cycle import _build_genus
from scanellome_db.candidate_state import load_candidate, review_key
from scanellome_db.registry import Entry, encode, migrate_bytes, parse, reason_code, refresh_json
from test_no_hit_review import ACC, GENUS
from test_review_removal import submit

QUERY = "ATG" + "CAA" * 595 + "CAG" * 3 + "TAA"
KEY = review_key(ACC, QUERY)


def make_deferred(repo, folder, reason="missing_ictv_status", host=True):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    entries = parse(migrate_bytes(repo.root))
    entries[ACC] = Entry("deferred", reason_code(reason), False, False, "apply")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    refresh_json(repo.src)
    observations = [
        dict(accession=ACC, sequence=seq, reasons=[reason], kind=kind, origin="4"*64, header=ACC)
        for kind, seq in [("download", "AAA" + QUERY + "AAA"), ("orf1", QUERY)]
    ]
    samples = {ACC + ".1": dict(source_host="Pan troglodytes", country="NA", collection_date="NA")} if host else {}
    _build_genus(repo, GENUS, folder, requested_version="2026.1", threads=1,
                 observations=observations, samples=samples)
    return load_candidate(repo, GENUS)


def recheck_request(bundle):
    return dict(action="recheck", actor="curator", request_id="b"*32, review_ids=[KEY],
                expected_state_sha256=bundle["state_sha256"])


def accept_request(bundle):
    return dict(action="accept_review", actor="curator", request_id="c"*32, review_id=KEY,
                expected_state_sha256=bundle["state_sha256"])


def ledger(bundle):
    return json.loads(bundle["files"]["review.json"])


def test_ready_needs_an_explicit_decision_and_host(repo, tmp_path):
    from scanellome_db.candidate_pages import render_review

    before = make_deferred(repo, tmp_path / "start", host=False)
    with pytest.raises(ValueError, match="before validation"):
        submit(repo, tmp_path / "early", accept_request(before))
    submit(repo, tmp_path / "run", recheck_request(before))
    bundle = load_candidate(repo, GENUS)
    assert bundle["state"]["generation"] == before["state"]["generation"] + 1
    for name, data in before["files"].items():
        if name not in {"review.json", "review.tsv", "state.json"}:
            assert bundle["files"][name] == data
    assert parse(repo.history.read_bytes())[ACC] == Entry("review", "ready_for_validation", False, False, "apply")
    assert not list(repo.src.glob(f"db_*/*/{ACC}*.fasta"))
    for row in ledger(bundle)["records"].values():
        assert row["status"] == "open" and row["reasons"] == ["ready_for_validation"]
        assert row["prior_holds"][0]["reasons"] == ["missing_ictv_status"]
    bundle["review_lookup"] = {"HOST": [["Pt", "Pan_troglodytes"]]}
    page = render_review(GENUS, bundle)
    assert "data-recheck=" not in page
    for action in ["accept", "remove"]:
        assert f'data-{action}="{KEY}"' in page
    assert 'data-needs_host="true"' in page and 'data-previous="missing_ictv_status"' in page
    assert 'data-species="' + GENUS + '-hominid1"' in page
    for n, host in enumerate([{}, {"host": "Unknown_name"}]):
        with pytest.raises(ValueError, match="host"):
            submit(repo, tmp_path / f"unverified{n}", accept_request(bundle) | host)
    with pytest.raises(ValueError, match="Candidate changed"):
        submit(repo, tmp_path / "stale", recheck_request(before))
    assert load_candidate(repo, GENUS) == {k: v for k, v in bundle.items() if k != "review_lookup"}
    submit(repo, tmp_path / "valid", accept_request(bundle) | {"host": "Pan_troglodytes"})
    after = load_candidate(repo, GENUS)
    assert all(r["status"] == "validated" for r in ledger(after)["records"].values())
    assert parse(repo.history.read_bytes())[ACC].in_database


def test_simultaneous_reasons_and_repeated_recheck(repo, tmp_path, monkeypatch):
    from scanellome_db import review_edit
    from scanellome_db.review_reasons import previous_reasons
    from scanellome_db.review_recheck import verify_transition

    before = make_deferred(repo, tmp_path / "start")
    reason = "reference_review=REF1+missing_ictv_status"
    def still_held(*args, recheck, **kwargs):
        recheck[ACC] = dict(species=GENUS + "-hominid1", reference="REF1")
        return set(), [(GENUS, ACC, "deferred", reason)]
    monkeypatch.setattr(review_edit, "_check_records", still_held)
    for index in range(2):
        initial = parse(repo.history.read_bytes())
        request = recheck_request(before) | {"request_id": str(index) * 32}
        submit(repo, tmp_path / f"run{index}", request)
        after = load_candidate(repo, GENUS)
        entries = parse(repo.history.read_bytes())
        verify_transition(repo, before, after, request, initial, entries)
        assert entries[ACC] == Entry("deferred", reason_code(reason), False, False, "apply")
        for row in ledger(after)["records"].values():
            assert row["reasons"] == sorted(reason.split("+"))
            assert not previous_reasons(row) and len(row["prior_holds"]) == 1
            assert row["status"] == "open"
        before = after


def test_two_cases_one_generation_and_no_implicit_members(repo, tmp_path, monkeypatch):
    from scanellome_db import review_edit
    from scanellome_db.review_removal import eligible_removals

    make_deferred(repo, tmp_path / "first")
    other = "ZZ123459"
    key = review_key(other, QUERY)
    entries = parse(repo.history.read_bytes())
    entries[other] = entries[ACC]
    repo.history.write_bytes(encode(entries))
    refresh_json(repo.src)
    _build_genus(repo, GENUS, tmp_path / "second", requested_version="2026.1", threads=1, observations=[
        dict(accession=other, sequence=QUERY, reasons=["missing_ictv_status"], kind="orf1",
             origin="7"*64, header=other)])
    before = load_candidate(repo, GENUS)
    def mixed(repo, genus, queries, *args, recheck, **kwargs):
        assert set(queries) == {ACC, other}
        recheck[ACC] = dict(species=GENUS + "-hominid1", reference="REF1")
        return set(), [(GENUS, ACC, "review", "candidate_qc:possible_frameshift"),
                       (GENUS, other, "review", "multiple_species")]
    monkeypatch.setattr(review_edit, "_check_records", mixed)
    request = recheck_request(before) | {"review_ids": sorted([KEY, key])}
    with pytest.raises(ValueError, match="verified hold"):
        submit(repo, tmp_path / "invalid", request | {"review_ids": [KEY, "f"*64]})
    assert load_candidate(repo, GENUS) == before and parse(repo.history.read_bytes()) == entries
    submit(repo, tmp_path / "run", request)
    after = load_candidate(repo, GENUS)
    assert after["state"]["generation"] == before["state"]["generation"] + 1
    assert after["files"]["members.json"] == before["files"]["members.json"]
    assert eligible_removals(GENUS, after) == {KEY: ACC}
    records = ledger(after)["records"]
    assert records[key]["reasons"] == ["recheck_assignment_changed"]
    assert records[key]["recheck"]["issue"] == "multiple_species"
    assert all(row["status"] == "open" for row in records.values())


def test_recheck_rolls_back_after_export_failure(repo, tmp_path, monkeypatch):
    before = make_deferred(repo, tmp_path / "start")
    registry = repo.history.read_bytes()
    index = (repo.src / "accessions.json").read_bytes()
    def fail(*args):
        raise ValueError("export failed")
    monkeypatch.setattr("scanellome_db.candidate_annotations.export_snapshot", fail)
    with pytest.raises(ValueError, match="export failed"):
        submit(repo, tmp_path / "run", recheck_request(before))
    assert load_candidate(repo, GENUS) == before and repo.history.read_bytes() == registry
    assert (repo.src / "accessions.json").read_bytes() == index
