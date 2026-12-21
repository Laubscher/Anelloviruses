import json
import shutil

import pytest

from scanellome_db.acquisition import import_fasta
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_quality import CandidateQualityGate, QualityDecision
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import accession, read_fasta, records, write_fasta
from scanellome_db.registry import migrate_bytes, parse, refresh_json


GENUS = "Hetorquevirus"
ACC = "XY123456"
ORIGINAL = "ATGATGACGCAATGGCCC" + "CAACAG" * 299 + "TAA"


@pytest.fixture
def revision(repo, tmp_path):
    if not all(shutil.which(tool) for tool in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT unavailable")
    path = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1/{ACC}.fasta"
    write_fasta(path, [(ACC, ORIGINAL)])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    first = candidate_cycle(repo, [GENUS], tmp_path / "first", version="2026.1", refresh_only=True)
    assert first["status"] == "ready", first
    bundle = load_candidate(repo, GENUS)
    assert ACC.encode() in bundle["files"]["representatives.fasta"]
    request = dict(action="revise_start", accessions=[ACC], actor="curator", start_nt=4,
                   sequence_sha256=sha(ORIGINAL.encode()), expected_state_sha256=bundle["state_sha256"],
                   request_id="34682f02-e598-41c3-bbc2-24bc8008c436")
    return path, request


def update(repo, folder):
    incoming, snapshot = folder / "empty.fasta", folder / "input"
    incoming.write_text("")
    import_fasta(repo, GENUS, incoming, snapshot, orf1=True)
    result = candidate_cycle(repo, [GENUS], folder / "update", input=snapshot)
    assert result["status"] == "ready", result
    return load_candidate(repo, GENUS)["files"]


@pytest.mark.parametrize("start", [4, 7])
def test_revision_withdraws_then_rechecks_on_update(repo, revision, tmp_path, start):
    path, request = revision
    baseline = repo.fasta / f"{GENUS}_2025.3.fasta"
    original_release = baseline.read_bytes()
    request["start_nt"] = start
    result = candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    assert result["status"] == "ready", result
    assert parse(repo.history.read_bytes())[ACC].status == "excluded"
    assert read_fasta(path) == [(ACC, ORIGINAL)]
    pending = load_candidate(repo, GENUS)["files"]
    for name in ("all_sequences.fasta", "representatives.fasta"):
        assert ACC.encode() not in pending[name]
    candidate_cycle(repo, [GENUS], tmp_path / "refresh", refresh_only=True)
    assert ACC.encode() not in load_candidate(repo, GENUS)["files"]["all_sequences.fasta"]
    after = update(repo, tmp_path)
    assert parse(repo.history.read_bytes())[ACC].status == "integrated"
    assert read_fasta(path) == [(ACC, ORIGINAL[start - 1:])]
    assert json.loads(after["members.json"])[ACC]["status"] == "eligible"
    seqs = records(after["all_sequences.fasta"].decode())
    assert [s for h, s in seqs if accession(h) == ACC] == [ORIGINAL[start - 1:]]
    assert baseline.read_bytes() == original_release
    assert not candidate_cycle(repo, [GENUS], tmp_path / "again", refresh_only=True)["changed_files"]


def test_revision_rejects_stale_or_inconsistent_requests(repo, revision, tmp_path):
    path, request = revision
    registry = repo.history.read_bytes()
    invalid = [dict(start_nt=n) for n in (1, 2, 10, 12, -2, 4000, "4", True)]
    invalid += [dict(sequence_sha256="0" * 64), dict(expected_state_sha256="0" * 64),
                dict(accessions=[ACC, ACC]), dict(accessions=["XY000000"])]
    for index, changes in enumerate(invalid):
        with pytest.raises(ValueError):
            candidate_cycle(repo, [GENUS], tmp_path / str(index),
                            refresh_only=True, resolution={**request, **changes})
    assert repo.history.read_bytes() == registry
    assert read_fasta(path) == [(ACC, ORIGINAL)]
    assert load_candidate(repo, GENUS)["state_sha256"] == request["expected_state_sha256"]


def test_correction_failing_qc_does_not_reenter_tree(repo, revision, tmp_path, monkeypatch):
    _, request = revision
    candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    checked = []

    def hold(self, acc, sequence, species):
        assert all(row[1] != acc for rows in self.references.by_root.values() for row in rows)
        checked.append((acc, sequence))
        return QualityDecision("possible_frameshift")

    monkeypatch.setattr(CandidateQualityGate, "evaluate", hold)
    after = update(repo, tmp_path)
    assert checked == [(ACC, ORIGINAL[3:])]
    assert parse(repo.history.read_bytes())[ACC].status != "integrated"
    assert ACC.encode() not in after["all_sequences.fasta"]
    assert ACC.encode() not in after["representatives.fasta"]


def test_revision_persistence_after_a_commit(repo, revision, tmp_path):
    from scanellome_db.candidate_actions import git, prepare_producer, finalize_candidates
    from scanellome_db.start_revision import verify_replacement

    path, request = revision
    candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    git(repo.root, "init", "-q", "--initial-branch=dev")
    git(repo.root, "add", "src", "candidates", "FASTA")
    git(repo.root, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "queue")
    base = repo.revision()
    update(repo, tmp_path)
    output = tmp_path / "update"
    result = json.loads((output / "cycle.json").read_bytes())
    prepare_producer(repo.root, output, result, base_sha=base, origin_sha=base, run_id=1, run_attempt=1)
    name = path.relative_to(repo.root).as_posix()
    assert name in result["changed_files"]
    expected = path.read_bytes()
    path.write_bytes(expected.replace(b"CAA", b"GGA", 1))
    with pytest.raises(ValueError, match="cannot be replaced"):
        verify_replacement(repo.root, base, name, result["changed_files"])
    path.write_bytes(expected)
    committed = finalize_candidates(repo.root, output)
    assert git(repo.root, "show", committed["source_sha"] + ":" + name) == expected
    assert git(repo.root, "show", base + ":" + name) != expected
    assert git(repo.root, "show", committed["source_sha"] + ":candidates/" + GENUS
               + "/sequences/" + request["sequence_sha256"] + ".fasta").decode().splitlines()[-1] == ORIGINAL


def test_staged_update_and_published_record(repo, revision, tmp_path, monkeypatch):
    from scanellome_db import candidate_cycle as cycle
    path, request = revision
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    published.write_bytes(load_candidate(repo, GENUS)["files"]["representatives.fasta"])
    before = published.read_bytes()
    candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    def empty(repo, genera, folder, **kwargs):
        incoming = tmp_path / "empty.fasta"
        incoming.write_text("")
        return import_fasta(repo, GENUS, incoming, folder, orf1=True)
    monkeypatch.setattr(cycle, "collect", empty)
    for stage in ("prepare", "classify", "assemble"):
        result = candidate_cycle(repo, [GENUS], tmp_path / "jobs", ci_stage=stage)
        if stage != "assemble":
            assert read_fasta(path) == [(ACC, ORIGINAL)]
    assert result["status"] == "ready", result
    assert read_fasta(path) == [(ACC, ORIGINAL[3:])]
    assert candidate_cycle(repo, [GENUS], tmp_path / "refresh", refresh_only=True)["status"] == "ready"
    assert published.read_bytes() == before


def test_failed_assembly_keeps_pending_revision(repo, revision, tmp_path, monkeypatch):
    from scanellome_db import candidate_cycle as cycle
    path, request = revision
    candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    before = load_candidate(repo, GENUS)
    previous = repo.history.read_bytes()
    def fail(*args, **kwargs):
        raise RuntimeError("simulated cluster failure")
    monkeypatch.setattr(cycle, "build_representatives", fail)
    with pytest.raises(ValueError, match="simulated cluster failure"):
        update(repo, tmp_path)
    assert load_candidate(repo, GENUS) == before
    assert read_fasta(path) == [(ACC, ORIGINAL)]
    assert repo.history.read_bytes() == previous


def additional_member(repo, revision, tmp_path):
    path, request = revision
    peer = "XY123457"
    write_fasta(path.with_name(peer + ".fasta"), [(peer, ORIGINAL[3:])])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    assert candidate_cycle(repo, [GENUS], tmp_path / "peer", refresh_only=True)["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    assert json.loads(bundle["files"]["members.json"])[peer]["representative"] == ACC
    return peer, {**request, "expected_state_sha256": bundle["state_sha256"]}


def test_wait_for_leader_before_reclustering(repo, revision, tmp_path):
    from scanellome_db.candidate_annotations import annotation_context
    peer, request = additional_member(repo, revision, tmp_path)
    for step, change in [("edit", request), ("refresh", None)]:
        candidate_cycle(repo, [GENUS], tmp_path / step, refresh_only=True, resolution=change)
        bundle = load_candidate(repo, GENUS)
        files = bundle["files"]
        row = json.loads(files["members.json"])[peer]
        assert row["status"] == "eligible" and row["representative"] is None
        assert row["pending_representative"] == ACC
        assert peer.encode() in files["all_sequences.fasta"] and ACC.encode() not in files["all_sequences.fasta"]
        assert peer.encode() not in files["representatives.fasta"]
        assert annotation_context(GENUS, bundle)["clusters"]
    files = update(repo, tmp_path)
    assert ACC.encode() in files["representatives.fasta"]
    assert peer.encode() not in files["representatives.fasta"]
    row = json.loads(files["members.json"])[peer]
    assert row["representative"] == ACC and "pending_representative" not in row


def test_ordinary_withdrawal_remains_distinct(repo, revision, tmp_path):
    peer, request = additional_member(repo, revision, tmp_path)
    request = {k: v for k, v in request.items() if k not in {"start_nt", "sequence_sha256"}}
    request["action"] = "withdraw"
    candidate_cycle(repo, [GENUS], tmp_path / "edit", refresh_only=True, resolution=request)
    bundle = load_candidate(repo, GENUS)
    assert peer.encode() in bundle["files"]["representatives.fasta"]


def start_batch(peer, request):
    return {k: v for k, v in request.items() if k not in {"accessions", "start_nt", "sequence_sha256"}} | {
        "revisions": [
            dict(accession=ACC, sequence_sha256=sha(ORIGINAL.encode()), start_nt=4),
            dict(accession=peer, sequence_sha256=sha(ORIGINAL[3:].encode()), start_nt=4),
        ]
    }


def test_batch_keeps_one_pending_snapshot_and_verifies_both_replacements(repo, revision, tmp_path):
    from scanellome_db.candidate_actions import git, prepare_producer, finalize_candidates
    from scanellome_db.review_board import approved_start

    peer, request = additional_member(repo, revision, tmp_path)
    request = start_batch(peer, request)
    before = load_candidate(repo, GENUS)
    output = tmp_path / "batch"
    candidate_cycle(repo, [GENUS], output, refresh_only=True, resolution=request)
    pending = load_candidate(repo, GENUS)
    assert pending["state"]["generation"] == before["state"]["generation"] + 1
    review = json.loads(pending["files"]["review.json"])
    assert review["decisions"] == [request]
    assert set(review["start_revisions"]) == {ACC, peer}
    for acc in (ACC, peer):
        item, = review["start_revisions"][acc]
        assert item["status"] == "pending" and item["cluster_members"] == {}
        assert item["was_representative"] == (acc == ACC)
        assert acc.encode() not in pending["files"]["all_sequences.fasta"]
        assert parse(repo.history.read_bytes())[acc].reason == "start_revision_pending"

    git(repo.root, "init", "-q", "--initial-branch=dev")
    git(repo.root, "add", "src", "candidates", "FASTA")
    git(repo.root, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "queue")
    base = repo.revision()
    files = update(repo, tmp_path)
    after = json.loads(files["review.json"])
    rows = {row["accession"]: row for row in after["records"].values()}
    result = json.loads((tmp_path / "update/cycle.json").read_bytes())
    prepare_producer(repo.root, tmp_path / "update", result, base_sha=base, origin_sha=base, run_id=1, run_attempt=1)
    committed = finalize_candidates(repo.root, tmp_path / "update")
    for acc, seq in ((ACC, ORIGINAL[3:]), (peer, ORIGINAL[6:])):
        item, = after["start_revisions"][acc]
        assert item["status"] == "accepted" and approved_start(after, rows[acc]) == 4
        assert parse(repo.history.read_bytes())[acc].status == "integrated"
        assert json.loads(files["members.json"])[acc]["status"] == "eligible"
        assert git(repo.root, "show", committed["source_sha"] + ":" + item["path"]).decode().splitlines()[-1] == seq


def test_batch_rejects_invalid_second_edit_or_failed_assembly_atomically(repo, revision, tmp_path, monkeypatch):
    from scanellome_db import candidate_cycle as cycle

    peer, request = additional_member(repo, revision, tmp_path)
    request = start_batch(peer, request)
    original = load_candidate(repo, GENUS)
    registry = repo.history.read_bytes()
    first, second = request["revisions"]
    for i, change in enumerate([
        dict(start_nt=10), dict(sequence_sha256="0" * 64), dict(accession="UNKNOWN"),
    ]):
        bad = dict(request, revisions=[first, second | change])
        with pytest.raises(ValueError):
            candidate_cycle(repo, [GENUS], tmp_path / str(i), refresh_only=True, resolution=bad)
        assert repo.history.read_bytes() == registry
        assert load_candidate(repo, GENUS) == original

    def fail(*args, **kwargs):
        raise RuntimeError("simulated assembly failure")

    monkeypatch.setattr(cycle, "build_representatives", fail)
    with pytest.raises(ValueError, match="simulated assembly failure"):
        candidate_cycle(repo, [GENUS], tmp_path / "failed", refresh_only=True, resolution=request)
    assert repo.history.read_bytes() == registry
    assert load_candidate(repo, GENUS) == original
