"""Immutable all-sequence candidate inputs and published-representative identity."""

import json
import shutil

import pytest

from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.registry import migrate_bytes


@pytest.fixture
def registered(repo):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    return repo


def refresh(repo, tmp_path, name="run", genus="he"):
    result = candidate_cycle(repo, [genus], tmp_path / name, refresh_only=True)
    assert result["status"] == "ready", result
    return result, load_candidate(repo, result["exports"][0]["genus"])


def test_covered_accessions_enter_tree_without_becoming_representatives(registered, tmp_path):
    repo = registered
    folder = repo.src / "db_Hetorquevirus-NA/Hetorquevirus-hominid1"
    sequence = read_fasta(next(folder.glob("*.fasta")))[0][1]
    write_fasta(folder / "XY123456.fasta", [("XY123456", sequence)])
    result, bundle = refresh(repo, tmp_path)
    files, state = bundle["files"], bundle["state"]
    descriptor = json.loads(files["tree_snapshot.json"])
    assert b">XY123456," in files["all_sequences.fasta"]
    assert b">XY123456," not in files["representatives.fasta"]
    assert state["counts"]["tree_sequences"] == 2
    assert state["counts"]["representatives"] == 1
    assert descriptor["representatives"] == descriptor["published_representatives"]
    assert descriptor["sha256"] == sha(files["all_sequences.fasta"]) == state["all_sequences_sha256"]
    export = tmp_path / "run/representatives/Hetorquevirus"
    assert (export / "candidate_sequences.fasta").read_bytes() == files["all_sequences.fasta"]
    assert json.loads((export / "run.json").read_text())["candidate_tree"] == descriptor
    assert "candidates/Hetorquevirus/all_sequences.fasta" in result["changed_files"]
    _, second = refresh(repo, tmp_path, "repeat")
    assert second["state_sha256"] == bundle["state_sha256"]


def test_published_baseline_changes_only_after_actual_publication(registered, tmp_path):
    repo, genus = registered, "Hetorquevirus"
    folder = repo.src / f"db_{genus}-NA/{genus}-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", "ATG" + "GAT" * 598 + "TAA")])
    _, first = refresh(repo, tmp_path)
    snapshot = json.loads(first["files"]["tree_snapshot.json"])
    assert "XY123456" in snapshot["representatives"]
    assert "XY123456" not in snapshot["published_representatives"]
    _, second = refresh(repo, tmp_path, "repeat")
    assert second["state_sha256"] == first["state_sha256"]
    (repo.fasta / f"{genus}_{first['state']['target_version']}.fasta").write_bytes(first["files"]["representatives.fasta"])
    _, published = refresh(repo, tmp_path, "published")
    updated = json.loads(published["files"]["tree_snapshot.json"])
    assert "XY123456" in updated["published_representatives"]
    assert updated["published_fasta_sha256"] != snapshot["published_fasta_sha256"]
    assert published["state"]["target_version"] != first["state"]["target_version"]
    assert published["state"]["generation"] == 0
    assert published["state"]["parent_state_sha256"] == first["state_sha256"]


def test_bad_new_sequence_is_reviewed_without_entering_tree(registered, tmp_path):
    folder = registered.src / "db_Hetorquevirus-NA/Hetorquevirus-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", "ATG" + "CAA" * 598 + "TA")])
    _, bundle = refresh(registered, tmp_path)
    assert b"XY123456" not in bundle["files"]["all_sequences.fasta"]
    assert b"XY123456" not in bundle["files"]["representatives.fasta"]
    ledger = json.loads(bundle["files"]["review.json"])
    assert [row["accession"] for row in ledger["records"].values()] == ["XY123456"]
    assert bundle["state"]["counts"]["tree_sequences"] == 1


def test_unalignable_historical_rep_is_preserved_with_explicit_omission(registered, tmp_path):
    repo, genus = registered, "Hetorquevirus"
    published = repo.fasta / f"{genus}_2025.3.fasta"
    header, sequence = read_fasta(published)[0]
    write_fasta(published, [(header, sequence[:-1])])
    folder = repo.src / f"db_{genus}-NA/{genus}-hominid1"
    source = next(folder.glob("*.fasta"))
    write_fasta(source, [(source.stem, sequence[:-1])])
    _, bundle = refresh(repo, tmp_path)
    assert bundle["files"]["representatives.fasta"] == published.read_bytes()
    assert bundle["files"]["all_sequences.fasta"] == b""
    descriptor = json.loads(bundle["files"]["tree_snapshot.json"])
    assert descriptor["omitted_records"][0]["accession"] == source.stem
    assert descriptor["omitted_records"][0]["reason"] == "orf1_frame"
    assert bundle["state"]["counts"]["tree_sequences"] == 0
    _, repeated = refresh(repo, tmp_path, "repeat")
    assert repeated["state_sha256"] == bundle["state_sha256"]


def test_group_snapshot_is_bound_to_exact_retained_group_counts(registered, tmp_path):
    _, bundle = refresh(registered, tmp_path, genus="alpha")
    assert json.loads(bundle["files"]["tree_snapshot.json"])["groups"] == {"A": 1}
    path = registered.root / "candidates/Alphatorquevirus/all_sequences.fasta"
    path.write_bytes(path.read_bytes().replace(b"CAA", b"GAT", 1))
    with pytest.raises(ValueError, match="checksum"):
        load_candidate(registered, "Alphatorquevirus")


def test_old_candidate_state_upgrades_without_changing_representatives(registered, tmp_path):
    _, first = refresh(registered, tmp_path)
    folder = registered.root / "candidates/Hetorquevirus"
    state = first["state"].copy()
    state.pop("all_sequences_sha256")
    state.pop("tree_snapshot_sha256")
    state["counts"].pop("tree_sequences")
    (folder / "all_sequences.fasta").unlink()
    (folder / "tree_snapshot.json").unlink()
    (folder / "state.json").write_text(json.dumps(state))
    old = load_candidate(registered, "Hetorquevirus")
    _, upgraded = refresh(registered, tmp_path, "upgrade")
    assert upgraded["files"]["representatives.fasta"] == old["files"]["representatives.fasta"]
    assert upgraded["state"]["parent_state_sha256"] == old["state_sha256"]
    assert upgraded["state"]["counts"]["tree_sequences"] == 1


def test_registry_exclusion_persists_before_failed_clustering(registered, tmp_path, monkeypatch):
    from importlib import import_module
    from scanellome_db.registry import Entry, encode, parse

    repo, genus = registered, "Hetorquevirus"
    folder = repo.src / f"db_{genus}-NA/{genus}-hominid1"
    sequence = read_fasta(next(folder.glob("*.fasta")))[0][1]
    write_fasta(folder / "XY123456.fasta", [("XY123456", sequence)])
    _, initial = refresh(repo, tmp_path)
    assert json.loads(initial["files"]["review.json"])["records"] == {}
    entries = parse(repo.history.read_bytes())
    entries["XY123456"] = Entry("excluded", "manual_withdrawal", True, True, "manual")
    repo.history.write_bytes(encode(entries))
    module = import_module("scanellome_db.candidate_cycle")
    original = module.build_representatives

    def unavailable(*args, **kwargs):
        raise RuntimeError("Clustering unavailable")

    monkeypatch.setattr(module, "build_representatives", unavailable)
    failed = candidate_cycle(repo, ["he"], tmp_path / "failed", refresh_only=True)
    assert failed["status"] == "incomplete"
    filtered = load_candidate(repo, genus)
    assert b"XY123456" not in filtered["files"]["all_sequences.fasta"]
    assert filtered["files"]["representatives.fasta"] == initial["files"]["representatives.fasta"]
    assert filtered["state"]["counts"]["tree_sequences"] == 1
    assert filtered["state"]["generation"] == initial["state"]["generation"] + 1
    assert "candidates/Hetorquevirus/all_sequences.fasta" in failed["changed_files"]
    repeated = candidate_cycle(repo, ["he"], tmp_path / "failed_again", refresh_only=True)
    assert repeated["status"] == "incomplete" and repeated["changed_files"] == []
    assert load_candidate(repo, genus)["state_sha256"] == filtered["state_sha256"]
    monkeypatch.setattr(module, "build_representatives", original)
    _, recovered = refresh(repo, tmp_path, "recovered")
    assert recovered["state_sha256"] == filtered["state_sha256"]
