"""Run assignments and quality decisions as one transaction on the original candidate."""

import json

import pytest

from scanellome_db.candidate_cycle import _build_genus
from scanellome_db.candidate_state import load_candidate, review_key, sha
from scanellome_db.registry import Entry, encode, parse, refresh_json
from scanellome_db.review_batch import validate_batch
from scanellome_db.review_batch_verify import verify_batch
from test_batch_guard import files
from test_no_hit_review import QUERY, source_snapshot
from test_review_removal import GENUS, decision, quality_repo, submit


SPECIES = GENUS + "-hominid1"
NEW = GENUS + "-homin1"
REP = "XY123452"
IGNORED = "XY123453"
FIRST, SECOND, HELD = "XY123461", "XY123462", "XY123463"
SEQUENCES = {FIRST: "ATG" + "CAA" * 597 + "CAGTAA", SECOND: "ATG" + "CAA" * 596 + "CAGCAGTAA", HELD: QUERY}


@pytest.fixture
def mixed(quality_repo, tmp_path):
    repo, _ = quality_repo
    entries = parse(repo.history.read_bytes())
    observations = []
    for acc, seq in SEQUENCES.items():
        reason = "no_hit" if acc == HELD else "multiple_species"
        entries[acc] = Entry("review", reason, False, False, "apply")
        for kind, sequence in [("download", "AAA" + seq), ("orf1", seq)]:
            observations.append(dict(accession=acc, sequence=sequence, reasons=[reason], kind=kind,
                                     origin="a" * 64, header=acc))
        if acc != HELD:
            observations[-1]["recombination"] = dict(
                status="signal" if acc == FIRST else "no_signal", sequence_sha256=sha(seq.encode()),
                host="Pan_troglodytes", species=[SPECIES, GENUS + "-hominid2"])
    repo.history.write_bytes(encode(entries))
    refresh_json(repo.src)
    _build_genus(repo, GENUS, tmp_path / "holds", requested_version="2026.1", threads=1, observations=observations)
    original = load_candidate(repo, GENUS)
    assignments = [dict(action="release", review_id=review_key(acc, seq), species=SPECIES)
                   for acc, seq in SEQUENCES.items()]
    assignments[0].update(monitor=True)
    assignments[-1].update(species="A/" + NEW + "/Homo_sapiens", monitor=True)
    assignments.extend([dict(action="exclude", review_id=decision(original, "XY123451")["review_id"], species=""),
                        dict(action="accept_review", review_id=decision(original, REP)["review_id"], monitor=True)])
    request = dict(action="review_batch", actor="curator", request_id="a" * 32, genus=GENUS,
                   expected_state_sha256=original["state_sha256"], decisions=assignments,
                   confirm_representatives=[REP], ignore_accessions=[IGNORED])
    return repo, original, request


def test_assignments_monitors_and_quality_use_one_generation(mixed, tmp_path, monkeypatch):
    from scanellome_db import candidate_review

    repo, original, request = mixed
    paths = files(repo)
    before = parse(repo.history.read_bytes())
    initial = candidate_review._release_references
    calls = []

    def load(*args):
        calls.append(True)
        return initial(*args)

    monkeypatch.setattr(candidate_review, "_release_references", load)
    submit(repo, tmp_path / "mixed", request)
    assert calls == [True]
    current = load_candidate(repo, GENUS)
    registry = parse(repo.history.read_bytes())
    sources = sorted(files(repo) - paths)
    assert len(sources) == 3
    verify_batch(repo, original, current, request, before, registry, paths, sources)
    assert current["state"]["generation"] == original["state"]["generation"] + 1
    review = json.loads(current["files"]["review.json"])
    assert review["decisions"][-1] == request
    assert set(review["monitored"]) == {FIRST, HELD, REP}
    assert review["monitored"][FIRST]["species"] == SPECIES
    assert review["monitored"][HELD]["species"] == NEW
    for acc in SEQUENCES:
        assert registry[acc] == Entry("integrated", "manual_release", True, True, "candidate_review")
        rows = [r for r in review["records"].values() if r["accession"] == acc]
        assert len(rows) == 2 and all(r["status"] == "validated" for r in rows)
        assert all(r["resolution"].get("monitor", False) == (acc != SECOND) for r in rows)
    assert registry[IGNORED] == before[IGNORED]
    assert all(r["status"] == "open" for r in review["records"].values() if r["accession"] == IGNORED)
    assert registry["XY123451"].status == "excluded"


@pytest.mark.parametrize("error", ["target", "wrong_id", "duplicate_ignore", "unknown_ignore", "quality", "verify"])
def test_assignments_fail_together(mixed, tmp_path, monkeypatch, error):
    repo, original, request = mixed
    before = source_snapshot(repo)
    if error == "target":
        request["decisions"][1]["species"] = GENUS + "-other"
    elif error == "wrong_id":
        request["decisions"][0]["review_id"] = review_key(FIRST, "AAA" + SEQUENCES[FIRST])
    elif error == "duplicate_ignore":
        request["ignore_accessions"] = [FIRST]
    elif error == "unknown_ignore":
        request["ignore_accessions"] = ["XY111111"]
    elif error == "quality":
        from scanellome_db.candidate_quality import CandidateQualityGate, QualityDecision

        monkeypatch.setattr(CandidateQualityGate, "evaluate", lambda *a: QualityDecision("possible_frameshift"))
    elif error == "verify":
        def fail(*args):
            assert (repo.src / ("db_" + GENUS + "-A") / NEW).is_dir()
            assert all(parse(repo.history.read_bytes())[a].in_database for a in SEQUENCES)
            raise ValueError("Final verification failed")

        monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="Final verification failed" if error == "verify" else None):
        submit(repo, tmp_path / "mixed", request)
    assert source_snapshot(repo) == before
    assert not (repo.src / ("db_" + GENUS + "-A") / NEW).exists()


def test_batch_assignment_contract():
    assign = dict(action="release", review_id="f" * 64, species=SPECIES)
    request = dict(action="review_batch", decisions=[assign], ignore_accessions=[IGNORED])
    assert validate_batch(request) == {"decisions", "ignore_accessions"}
    for invalid in (dict(monitor=False), dict(monitor=1), dict(host="Other"), dict(species=" "), dict(action="rescreen")):
        with pytest.raises(ValueError):
            validate_batch(request | {"decisions": [assign | invalid]})
    for invalid in ([], [15], [IGNORED, IGNORED], [SECOND, FIRST], [f"XY{n:06d}" for n in range(100)]):
        with pytest.raises(ValueError):
            validate_batch(request | {"ignore_accessions": invalid})
