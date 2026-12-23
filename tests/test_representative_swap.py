"""A manual promotion changes only the selected candidate cluster."""

from copy import deepcopy
import json
import shutil
import uuid

import pytest

from scanellome_db.candidate_annotations import _records, annotation_context
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import install_candidate, load_candidate, sha
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.registry import migrate_bytes
from scanellome_db.representative_swap import approved_swap, swap

GENUS = "Memtorquevirus"
NEW, THIRD = "XY123456", "XY123457"


@pytest.fixture
def cluster(repo, tmp_path):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    old, seq = read_fasta(next(folder.glob("*.fasta")))[0]
    for key in (NEW, THIRD):
        write_fasta(folder / (key + ".fasta"), [(key, seq)])
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    result = candidate_cycle(repo, ["mem"], tmp_path / "initial", refresh_only=True, version="2026.2")
    assert result["status"] == "ready", result
    return repo, old, load_candidate(repo, GENUS)


def test_swap_keeps_sequences_and_survives_refresh(cluster, tmp_path):
    repo, old, before = cluster
    request_id = str(uuid.uuid4())
    origin = repo.fasta / f"{GENUS}_2025.3.fasta"
    published = origin.read_bytes()
    receipt = dict(status="applied", reason="", request_sha256="c" * 64, base_state_sha256=before["state_sha256"])
    files = swap(repo, GENUS, before, old, NEW, "Manual review", receipt=(request_id, receipt))
    assert load_candidate(repo, GENUS) == before
    assert files["all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    assert set(_records(files["representatives.fasta"])) == {NEW}
    installed = install_candidate(repo, GENUS, files, expected_state_hash=before["state_sha256"])
    assert installed["state"]["generation"] == before["state"]["generation"] + 1
    assert installed["state"]["counts"] == before["state"]["counts"]
    assert (repo.root / "candidates" / f"{GENUS}_2026.2.fasta").read_bytes() == files["representatives.fasta"]
    context = annotation_context(GENUS, installed)
    assert context["receipts"][request_id] == receipt
    assert set(context["clusters"][NEW]["members"]) == {old, NEW, THIRD}
    review = json.loads(files["review.json"])
    change, = review["representative_swaps"]
    assert change["old"] == old and change["new"] == NEW and change["request_id"] == request_id
    assert change["version"] == "2026.2" and change["reason"] == "Manual review"
    assert set(change["direct_nt_coverage"]) == {old, NEW, THIRD}
    current = _records(files["representatives.fasta"])
    members = json.loads(files["members.json"])
    assert not approved_swap(old, ("mismatch", "ATGTAA"), current, members, review)
    next_files = swap(repo, GENUS, installed, NEW, THIRD, "Another review")
    install_candidate(repo, GENUS, next_files, expected_state_hash=installed["state_sha256"])
    result = candidate_cycle(repo, ["mem"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    updated = load_candidate(repo, GENUS)
    for name in ("representatives.fasta", "all_sequences.fasta", "members.json", "review.json"):
        assert updated["files"][name] == next_files[name]
    assert origin.read_bytes() == published
    restored = swap(repo, GENUS, updated, THIRD, old, "Restore original representative")
    assert restored["representatives.fasta"] == before["files"]["representatives.fasta"]
    assert restored["members.json"] == before["files"]["members.json"]


def test_cannot_move_an_outsider_or_demote_ictv_exemplar(cluster):
    repo, old, before = cluster
    for target in (old, "ZZ000001"):
        with pytest.raises(ValueError, match="eligible member"):
            swap(repo, GENUS, before, old, target, "Manual review")
    with pytest.raises(ValueError, match="reason"):
        swap(repo, GENUS, before, old, NEW, " ")
    policy = repo.root / "config/ictv_exemplars.tsv"
    policy.write_text("genus\tictv_species\taccession\taction\treplaces\treason\n"
                      f"{GENUS}\t{GENUS} hominid1\t{old}\tprefer\t\tReviewed\n")
    with pytest.raises(ValueError, match="ICTV exemplar"):
        swap(repo, GENUS, before, old, NEW, "Manual review")
    assert load_candidate(repo, GENUS) == before


def test_unverified_member_and_changed_source_block_swap(cluster):
    repo, old, before = cluster
    stale = deepcopy(before)
    members = json.loads(stale["files"]["members.json"])
    members[THIRD]["link_review"] = True
    stale["files"]["members.json"] = json.dumps(members).encode()
    stale["state"]["members_sha256"] = sha(stale["files"]["members.json"])
    stale["files"]["state.json"] = json.dumps(stale["state"]).encode()
    stale["state_sha256"] = sha(stale["files"]["state.json"])
    with pytest.raises(ValueError, match="Unverified cluster member"):
        swap(repo, GENUS, stale, old, NEW, "Manual review")
    write_fasta(next(repo.src.glob(f"db_{GENUS}*/*/{NEW}.fasta")), [(NEW, "ATGTAA")])
    with pytest.raises(ValueError, match="source differ"):
        swap(repo, GENUS, before, old, NEW, "Manual review")
    assert load_candidate(repo, GENUS) == before


def test_existing_genotype_rule_follows_swapped_representative(cluster, tmp_path):
    from scanellome_db.candidate_annotations import apply_requests, REQUEST_DIRECTORY, REQUEST_SCHEMA

    repo, old, initial = cluster
    key = annotation_context(GENUS, initial)["clusters"][old]["cluster_sha256"]
    path = repo.root / REQUEST_DIRECTORY / (GENUS + ".json")
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(dict(schema=REQUEST_SCHEMA, genus=GENUS, request_id=str(uuid.uuid4()),
                                   base_state_sha256=initial["state_sha256"],
                                   edits=[dict(field="GENOTYPE", value="A5", representative=old, cluster_sha256=key)])))
    assert apply_requests(repo, tmp_path / "annotated")["status"] == "ready"
    before = load_candidate(repo, GENUS)
    files = swap(repo, GENUS, before, old, NEW, "Manual review")
    assert files["all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    installed = install_candidate(repo, GENUS, files, expected_state_hash=before["state_sha256"])
    assert set(json.loads(files["annotations.json"])["rules"]) == {NEW}
    assert annotation_context(GENUS, installed)["clusters"][NEW]["genotypes"] == ["A5"]
    result = candidate_cycle(repo, ["mem"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    refreshed = load_candidate(repo, GENUS)
    assert refreshed["files"]["all_sequences.fasta"] == files["all_sequences.fasta"]
    assert annotation_context(GENUS, refreshed)["clusters"][NEW]["genotypes"] == ["A5"]


def test_queue_checks_selection_and_deduplicates_request(cluster, tmp_path):
    from scanellome_db.candidate_annotations import apply_requests, REQUEST_DIRECTORY, REQUEST_SCHEMA

    repo, old, initial = cluster
    path = repo.root / REQUEST_DIRECTORY / (GENUS + ".json")
    path.parent.mkdir(parents=True)
    key = annotation_context(GENUS, initial)["clusters"][old]["cluster_sha256"]
    request = dict(schema=REQUEST_SCHEMA, genus=GENUS, request_id=str(uuid.uuid4()),
                   base_state_sha256=initial["state_sha256"], edits=[dict(
                       field="REPRESENTATIVE", representative=old, value=NEW,
                       reason="Review of the aligned ORF1", cluster_sha256=key)])
    path.write_text(json.dumps(request))
    saved = apply_requests(repo, tmp_path / "saved")
    assert saved["requests"][0]["status"] == "applied", saved
    current = load_candidate(repo, GENUS)
    assert set(annotation_context(GENUS, current)["clusters"]) == {NEW}
    assert apply_requests(repo, tmp_path / "repeat")["status"] == "skipped"
    assert current == load_candidate(repo, GENUS)
    request["request_id"] = str(uuid.uuid4())
    path.write_text(json.dumps(request))
    rejected = apply_requests(repo, tmp_path / "stale")
    assert rejected["requests"][0]["status"] == "rejected"
    after = load_candidate(repo, GENUS)
    for name in ("representatives.fasta", "all_sequences.fasta", "members.json", "review.json"):
        assert current["files"][name] == after["files"][name]
