import json

import pytest

from scanellome_db.candidate_cycle import _build_genus, candidate_cycle
from scanellome_db.candidate_quality import CandidateQualityGate, QualityDecision
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import accession, read_fasta, records
from scanellome_db.registry import parse
from scanellome_db.review_edit import eligible_corrections, review_host, validate_correction
from test_review_removal import GENUS, decision, quality_repo, submit


def correction(bundle, acc="XY123451"):
    request = decision(bundle, acc)
    row = json.loads(bundle["files"]["review.json"])["records"][request["review_id"]]
    request.pop("species")
    return dict(request, action="correct_orf1", note="Reviewed archive", sequence_sha256=row["sequence_sha256"],
                sequence="ATG" + "CAA" * 595 + "CAG" * 3 + "TAA")


def with_samples(repo, folder):
    sample = dict(source_host="Pan troglodytes", country="NA", collection_date="NA")
    _build_genus(repo, GENUS, folder, requested_version="2026.1", threads=1,
                 observations=[], samples={"XY123453.1": sample})
    return load_candidate(repo, GENUS)


def snapshot(repo):
    return (repo.history.read_bytes(), (repo.src / "accessions.json").read_bytes(),
            {p: p.read_bytes() for p in repo.src.glob("db_*/*/*.fasta")}, load_candidate(repo, GENUS)["files"])


@pytest.mark.parametrize("acc", ["XY123451", "XY123452", "XY123453"])
def test_approved_correction(quality_repo, tmp_path, acc):
    repo, before = quality_repo
    if acc == "XY123453":
        assert not review_host(before, acc)
        assert acc not in eligible_corrections(GENUS, before).values()
        before = with_samples(repo, tmp_path / "samples")
        assert review_host(before, acc) == "Pan_troglodytes"
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    baseline = published.read_bytes()
    request = correction(before, acc)
    assert eligible_corrections(GENUS, before)[request["review_id"]] == acc
    assert submit(repo, tmp_path / "edit", request)["status"] == "ready"
    after = load_candidate(repo, GENUS)
    assert after["state"]["generation"] == before["state"]["generation"] + 1
    assert published.read_bytes() == baseline
    assert all(after["files"][k] == raw for k, raw in before["files"].items() if k.startswith("sequences/"))
    review = json.loads(after["files"]["review.json"])
    result, = review["decisions"]
    assert "sequence" not in result and result["note"] == request["note"]
    assert result["accession"] == acc and result["revised_sha256"] == sha(request["sequence"].encode())
    assert result["was_representative"] == (acc == "XY123452")
    assert result["sequence_sha256"] == request["sequence_sha256"]
    for row in review["records"].values():
        if row["accession"] == acc:
            assert row["status"] == "superseded" and row["resolution"] == result
        else:
            assert row["status"] == "open"
    entry = parse(repo.history.read_bytes())[acc]
    assert entry.in_database and entry.status == "integrated" and entry.reason == "orf1_correction"
    path = repo.root / result["path"]
    assert path.name == acc + (".fasta" if acc == "XY123451" else ".Pt.fasta")
    assert read_fasta(path) == [(acc, request["sequence"])]
    all_rows = records(after["files"]["all_sequences.fasta"].decode())
    assert [seq for header, seq in all_rows if accession(header) == acc] == [request["sequence"]]
    if result["was_representative"]:
        reps = records(after["files"]["representatives.fasta"].decode())
        assert [seq for header, seq in reps if accession(header) == acc] == [request["sequence"]]
    assert not candidate_cycle(repo, [GENUS], tmp_path / "again", refresh_only=True)["changed_files"]
    with pytest.raises(ValueError, match="changed"):
        submit(repo, tmp_path / "stale", request)


def test_validate_correction(quality_repo):
    _, bundle = quality_repo
    request = correction(bundle)
    validate_correction(request)
    seq = request["sequence"]
    for bad in (None, seq.lower(), seq[:-1], seq[3:], seq[:9] + "TAA" + seq[12:], seq + seq * 7,
                seq[:7] + "Z" + seq[8:], seq + "\n"):
        with pytest.raises(ValueError):
            validate_correction(dict(request, sequence=bad))
    for bad in (None, "", " ", " leading", "first\nsecond", "x" * 301):
        with pytest.raises(ValueError):
            validate_correction(dict(request, note=bad))
    for edit in (dict(review_id="bad"), dict(sequence_sha256=sha(seq.encode())), dict(review_ids=[]),
                 dict(action="release"), dict(species="")):
        with pytest.raises(ValueError):
            validate_correction(request | edit)


def test_correction_fails_closed(quality_repo, tmp_path):
    repo, before = quality_repo
    saved = snapshot(repo)
    request = correction(before)
    for i, edit in enumerate([dict(actor=""), dict(request_id=""), dict(genus="Betatorquevirus"),
                              dict(expected_state_sha256=None), dict(sequence_sha256="0"*64),
                              dict(review_id="a"*64), correction(before, "XY123453"),
                              dict(sequence="ATG" + "NNN"*598 + "TAA")]):
        with pytest.raises(ValueError):
            submit(repo, tmp_path / str(i), request | edit)
        assert snapshot(repo) == saved


def test_correction_requires_quality_clearance(quality_repo, tmp_path, monkeypatch):
    repo, before = quality_repo
    saved = snapshot(repo)
    checks = []

    def hold(self, acc, sequence, species):
        assert all(a != acc for rows in self.references.by_root.values() for _, a, _ in rows)
        checks.append(acc)
        return QualityDecision("possible_frameshift")

    monkeypatch.setattr(CandidateQualityGate, "evaluate", hold)
    with pytest.raises(ValueError, match="still requires review"):
        submit(repo, tmp_path / "qc", correction(before))
    assert checks == ["XY123451"] and snapshot(repo) == saved


@pytest.mark.parametrize("acc", ["XY123451", "XY123453"])
def test_failed_correction_rolls_back(quality_repo, tmp_path, monkeypatch, acc):
    repo, before = quality_repo
    if acc == "XY123453":
        before = with_samples(repo, tmp_path / "samples")
    saved = snapshot(repo)

    def fail(*args):
        assert load_candidate(repo, GENUS)["state"]["generation"] == before["state"]["generation"] + 1
        raise ValueError("final check failed")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="final check failed"):
        submit(repo, tmp_path / "edit", correction(before, acc))
    assert snapshot(repo) == saved


def test_unverified_new_host_blocks_only_that_record(quality_repo, tmp_path):
    repo, before = quality_repo
    with_samples(repo, tmp_path / "samples")
    sample = dict(source_host="Homo sapiens", country="NA", collection_date="NA")
    _build_genus(repo, GENUS, tmp_path / "mixed", requested_version="2026.1", threads=1,
                 observations=[], samples={"XY123453.2": sample})
    current = load_candidate(repo, GENUS)
    assert not review_host(current, "XY123453")
    assert set(eligible_corrections(GENUS, current).values()) == {"XY123451", "XY123452"}
    saved = snapshot(repo)
    with pytest.raises(ValueError, match="verified host"):
        submit(repo, tmp_path / "edit", correction(current, "XY123453"))
    assert snapshot(repo) == saved


def test_correction_refuses_changed_source(quality_repo, tmp_path):
    repo, before = quality_repo
    path, = repo.src.glob("db_*/*/XY123451.fasta")
    path.write_bytes(path.read_bytes() + b"A\n")
    saved = snapshot(repo)
    with pytest.raises(ValueError, match="individual sequence has changed"):
        submit(repo, tmp_path / "edit", correction(before))
    assert snapshot(repo) == saved
