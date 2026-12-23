"""Persistent candidate generation, incremental baselines and run isolation."""
import json
from pathlib import Path
import shutil

import pytest

from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import candidate_lease, load_candidate, observe_review, empty_review
from scanellome_db.core import write_fasta
from scanellome_db.registry import encode, migrate_bytes


@pytest.fixture
def registered(repo):
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    return repo


def have_tools():
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")


def test_refresh_keeps_published_and_has_stable_noop_state(registered, tmp_path):
    have_tools()
    repo = registered
    published = {p.name: p.read_bytes() for p in repo.fasta.glob("*.fasta")}
    first = candidate_cycle(repo, ["he"], tmp_path / "first", version="2026.1", refresh_only=True)
    assert first["status"] == "ready", first
    current = load_candidate(repo, "Hetorquevirus")
    assert current["state"]["generation"] == 0
    assert current["state"]["parent_state_sha256"] is None
    assert current["state"]["counts"]["representatives"] == 1
    assert current["state"]["base_commit"] is None
    second = candidate_cycle(repo, ["he"], tmp_path / "second", refresh_only=True)
    assert second["status"] == "ready", second
    assert second["changed_files"] == []
    assert load_candidate(repo, "Hetorquevirus")["state_sha256"] == current["state_sha256"]
    assert {p.name: p.read_bytes() for p in repo.fasta.glob("*.fasta")} == published


def test_duplicate_run_is_skipped_without_touching_active_output(registered, tmp_path):
    out = tmp_path / "busy"
    with candidate_lease(registered) as acquired:
        assert acquired
        result = candidate_cycle(registered, ["he"], out, refresh_only=True)
        assert result["status"] == "skipped" and result["reason"] == "busy"
        assert not out.exists()
    with candidate_lease(registered) as acquired:
        assert acquired


def test_primates_refresh_matches_explicit_named_genus_selection(registered, tmp_path):
    from scanellome_db.config import GENERA
    have_tools()
    alias = candidate_cycle(registered, ["primates"], tmp_path / "alias", version="2026.1", refresh_only=True)
    assert alias["status"] == "ready", alias
    assert [row["genus"] for row in alias["exports"]] == list(GENERA.values())
    explicit = candidate_cycle(registered, list(GENERA.values()), tmp_path / "explicit", version="2026.1", refresh_only=True)
    assert explicit["status"] == "ready", explicit
    assert explicit["changed_files"] == []
    assert [(row["genus"], row["state_sha256"]) for row in explicit["exports"]] == [(row["genus"], row["state_sha256"]) for row in alias["exports"]]
    assert not (registered.root / "candidates/Unclassified").exists()
    with pytest.raises(ValueError, match="acquisition source"):
        candidate_cycle(registered, ["Unclassified"], tmp_path / "invalid", refresh_only=True)


def test_new_invalid_record_is_held_without_removing_historical(registered, tmp_path):
    have_tools()
    repo = registered
    folder = repo.src / "db_Hetorquevirus-NA/Hetorquevirus-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", "ATG" + "CAA" * 598 + "TA")])
    result = candidate_cycle(repo, ["he"], tmp_path / "held", version="2026.1", refresh_only=True)
    assert result["status"] == "ready", result
    bundle = load_candidate(repo, "Hetorquevirus")
    assert b"XY123456" not in bundle["files"]["representatives.fasta"]
    review = json.loads(bundle["files"]["review.json"])
    row = next(iter(review["records"].values()))
    assert row["accession"] == "XY123456" and row["status"] == "open"
    assert (folder / "XY123456.fasta").exists()
    assert bundle["state"]["counts"]["representatives"] == 1


def test_incremental_candidate_retains_previously_added_representative(registered, tmp_path):
    have_tools()
    repo = registered
    genus = "Hetorquevirus"
    folder = repo.src / f"db_{genus}-NA/{genus}-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", "ATG" + "GAT" * 598 + "TAA")])
    one = candidate_cycle(repo, ["he"], tmp_path / "add1", version="2026.1", refresh_only=True)
    assert one["status"] == "ready", one
    original = load_candidate(repo, genus)
    assert b">XY123456," in original["files"]["representatives.fasta"]
    write_fasta(folder / "XY123457.fasta", [("XY123457", "ATG" + "GAT" * 599 + "TAA")])
    two = candidate_cycle(repo, ["he"], tmp_path / "add2", refresh_only=True)
    assert two["status"] == "ready", two
    updated = load_candidate(repo, genus)
    assert updated["files"]["representatives.fasta"] == original["files"]["representatives.fasta"]
    assert updated["state"]["parent_state_sha256"] == original["state_sha256"]
    assert updated["state"]["generation"] == original["state"]["generation"] + 1 == 1
    assert updated["state"]["target_version"] == "2026.1"


def test_review_deduplicates_identical_variant_but_preserves_different_sequence():
    review, sequences = empty_review("Hetorquevirus"), {}
    for origin in ("one", "two", "one"):
        observe_review(review, sequences, accession="XY123456", sequence="ATGCAATAA", reasons=["manual_review"], origin=origin)
    observe_review(review, sequences, accession="XY123456", sequence="ATGGATTAA", reasons=["manual_review"], origin="three")
    assert len(review["records"]) == len(sequences) == 2
    assert sorted(len(row["origins"]) for row in review["records"].values()) == [1, 1]


def test_unclassified_invalid_input_has_review_only_queue(registered, tmp_path):
    from scanellome_db.acquisition import import_fasta
    repo = registered
    source = tmp_path / "incoming.fasta"
    write_fasta(source, [("XY123456", "ATGTARTAA")])
    input_dir = tmp_path / "snapshot"
    import_fasta(repo, "Unclassified", source, input_dir, orf1=True, host="Homo_sapiens")
    result = candidate_cycle(repo, ["Unclassified"], tmp_path / "cycle", input=input_dir)
    assert result["status"] == "ready" and not result["exports"]
    folder = repo.root / "candidates/Unclassified"
    assert (folder / "review.json").is_file()
    assert not (folder / "state.json").exists() and not (folder / "representatives.fasta").exists()
    row, = json.loads((folder / "review.json").read_text())["records"].values()
    assert row["metadata_only"] and not row["sequence_file"] and row["sequence_length"] == 9
    assert not list(folder.rglob("*.fasta"))
    assert "candidates/Unclassified/review.json" in result["changed_files"]


def test_snapshot_genus_must_match_request(registered, tmp_path):
    from scanellome_db.acquisition import import_fasta
    source = tmp_path / "incoming.fasta"
    write_fasta(source, [("XY123456", "ATGCAATAA")])
    input_dir = tmp_path / "snapshot"
    import_fasta(registered, "beta", source, input_dir, orf1=True, host="Homo_sapiens")
    with pytest.raises(ValueError, match="snapshot genera"):
        candidate_cycle(registered, ["alpha"], tmp_path / "cycle", input=input_dir)


def test_explicit_validated_variant_is_not_quarantined_again(registered, tmp_path, monkeypatch):
    from scanellome_db.candidate_state import resolve_review
    from scanellome_db.registry import parse, Entry
    from scanellome_db import representatives
    have_tools()
    repo = registered
    genus = "Hetorquevirus"
    source = repo.src / f"db_{genus}-NA/{genus}-hominid1/XY123456.fasta"
    write_fasta(source, [("XY123456", "ATG" + "GAT" * 598 + "TAA")])
    rows = parse(repo.history.read_bytes())
    rows["XY123456"] = Entry("integrated", "manual_check", True, True, "manual")
    repo.history.write_bytes(encode(rows))
    original = representatives.screen
    def screen(*args, **kwargs):
        result = original(*args, **kwargs)
        stage = args[0]
        path = stage / "precluster_review.tsv"
        path.write_text(path.read_text().splitlines()[0] + "\nXY123456\tcandidate\tHetorquevirus_hominid1\t1800\tpossible_frameshift\t3\t3\t\t\t\t\tmanual_test\n")
        return result
    monkeypatch.setattr(representatives, "screen", screen)
    assert candidate_cycle(repo, ["he"], tmp_path / "held", version="2026.1", refresh_only=True)["status"] == "ready"
    bundle = load_candidate(repo, genus)
    ledger = json.loads(bundle["files"]["review.json"])
    key = next(iter(ledger["records"]))
    assert b"XY123456" not in bundle["files"]["representatives.fasta"]
    resolve_review(repo, genus, key, decision="validated", reason="Sequence checked manually", expected_state_hash=bundle["state_sha256"])
    result = candidate_cycle(repo, ["he"], tmp_path / "resolved", refresh_only=True)
    assert result["status"] == "ready", result
    bundle = load_candidate(repo, genus)
    assert b"XY123456" in bundle["files"]["representatives.fasta"]
    assert json.loads(bundle["files"]["review.json"])["records"][key]["status"] == "validated"


def test_completed_candidate_advances_target_after_publication(registered, tmp_path):
    have_tools()
    repo, genus = registered, "Hetorquevirus"
    assert candidate_cycle(repo, ["he"], tmp_path / "one", version="2026.1", refresh_only=True)["status"] == "ready"
    old = load_candidate(repo, genus)
    (repo.fasta / f"{genus}_2026.1.fasta").write_bytes(old["files"]["representatives.fasta"])
    assert candidate_cycle(repo, ["he"], tmp_path / "two", refresh_only=True)["status"] == "ready"
    assert load_candidate(repo, genus)["state"]["target_version"] == "2026.2"


def test_state_directory_symlink_is_refused(registered, tmp_path):
    link = registered.root / "candidates"
    target = tmp_path / "outside"
    target.mkdir()
    link.symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError, match="symbolic link"):
        load_candidate(registered, "Hetorquevirus")


def test_frozen_review_bootstrap_protects_previously_validated_selection(registered, tmp_path):
    from scanellome_db.metadata import annotated_records, database_records
    from scanellome_db.registry import parse, Entry, refresh_json
    from scanellome_db.representative_review import fasta_bytes, sha
    have_tools()
    repo, genus = registered, "Hetorquevirus"
    source = repo.src / f"db_{genus}-NA/{genus}-hominid1/XY123456.fasta"
    write_fasta(source, [("XY123456", "ATG" + "CAA" * 598 + "TAA")])
    entries = parse(repo.history.read_bytes())
    entries["XY123456"] = Entry("integrated", "reviewed", True, True, "manual")
    repo.history.write_bytes(encode(entries))
    refresh_json(repo.src)
    baseline = repo.fasta / f"{genus}_2025.3.fasta"
    old = annotated_records(baseline)
    current, _ = database_records(repo, genus, old)
    protected = {**old, "XY123456": current["XY123456"]}
    plan = dict(schema="scanellome-review-v1", status="review_only", genus=genus, version="2026.1", previous_sha256=sha(baseline.read_bytes()), all_sha256=sha(fasta_bytes(current)), remove_previous={}, flagged_all_only={}, protect_from_all=["XY123456"], protected_sha256=sha(fasta_bytes(protected)), representatives_sha256=sha(fasta_bytes(protected)))
    folder = repo.root / f"config/representatives/{genus}/2026.1"
    folder.mkdir(parents=True)
    (folder / "review.json").write_text(json.dumps(plan))
    result = candidate_cycle(repo, ["he"], tmp_path / "bootstrap", refresh_only=True)
    assert result["status"] == "ready", result
    bundle = load_candidate(repo, genus)
    assert bundle["state"]["target_version"] == "2026.1"
    assert bundle["files"]["representatives.fasta"] == fasta_bytes(protected)
    assert candidate_cycle(repo, ["he"], tmp_path / "increment", refresh_only=True)["status"] == "ready"
    assert load_candidate(repo, genus)["files"]["representatives.fasta"] == fasta_bytes(protected)


def test_interrupted_candidate_directory_swap_resumes(registered, tmp_path, monkeypatch):
    from scanellome_db.candidate_state import install_candidate, recover_candidates, snapshot_files
    have_tools()
    repo, genus = registered, "Hetorquevirus"
    assert candidate_cycle(repo, ["he"], tmp_path / "base", version="2026.1", refresh_only=True)["status"] == "ready"
    before = load_candidate(repo, genus)
    files, changed = snapshot_files(repo, genus, before["files"]["representatives.fasta"], json.loads(before["files"]["members.json"]), json.loads(before["files"]["review.json"]), {}, version="2026.2", counts=before["state"]["counts"], previous=before)
    assert changed
    rename = Path.rename
    def interrupted(path, target):
        if path.name.endswith(".next"):
            raise OSError("simulated process interruption")
        return rename(path, target)
    with candidate_lease(repo) as acquired:
        assert acquired
        monkeypatch.setattr(Path, "rename", interrupted)
        with pytest.raises(OSError, match="simulated"):
            install_candidate(repo, genus, files, expected_state_hash=before["state_sha256"])
        monkeypatch.setattr(Path, "rename", rename)
        recover_candidates(repo)
    after = load_candidate(repo, genus)
    assert after["state"]["target_version"] == "2026.2"
    assert not (repo.root / "candidates/Hetorquevirus_2026.1.fasta").exists()
    assert (repo.root / "candidates/Hetorquevirus_2026.2.fasta").read_bytes() == after["files"]["representatives.fasta"]
    assert after["state"]["parent_state_sha256"] == before["state_sha256"]
    assert after["files"]["representatives.fasta"] == before["files"]["representatives.fasta"]
    assert not list((repo.root / "candidates/.transactions").glob("*.json"))


def test_update_retains_download_metadata_and_extracted_alternatives_while_accepting_peer(registered, tmp_path):
    from scanellome_db.acquisition import import_fasta
    from scanellome_db.core import read_fasta
    from scanellome_db.candidate_state import sha
    have_tools()
    first_orf = "ATG" + "CAA" * 598 + "TAA"
    second_orf = "ATG" + "GAT" * 598 + "TAA"
    problematic_genome = first_orf + "TAA" + second_orf
    accepted_genome = "TAA" + first_orf + "TAA"
    source = tmp_path / "incoming.fasta"
    write_fasta(source, [("XY123456", problematic_genome), ("XY123457", accepted_genome)])
    snapshot = tmp_path / "snapshot"
    import_fasta(registered, "he", source, snapshot, orf1=False, host="Homo_sapiens")
    output = tmp_path / "cycle"
    result = candidate_cycle(registered, ["he"], output, version="2026.1", input=snapshot)
    assert result["status"] == "ready", result
    bundle = load_candidate(registered, "Hetorquevirus")
    ledger = json.loads(bundle["files"]["review.json"])
    held = [row for row in ledger["records"].values() if row["accession"] == "XY123456"]
    assert len(held) == 3
    assert {row["sequence_sha256"] for row in held} == {sha(seq.encode()) for seq in (problematic_genome, first_orf, second_orf)}
    assert all(row["status"] == "open" for row in held)
    assert {kind for row in held for kind in row["kinds"]} == {"download", "orf1"}
    assert len(list(read_fasta(output / "review/reports/orf/Hetorquevirus/multiple_ORFs.fasta"))) == 2
    for row in held:
        name = "sequences/" + row["sequence_sha256"] + ".fasta"
        if row["kinds"] == ["download"]:
            assert row["metadata_only"] and row["sequence_file"] == ""
            assert row["sequence_length"] == len(problematic_genome)
            assert name not in bundle["files"]
            assert "candidates/Hetorquevirus/" + name not in result["changed_files"]
            assert not (registered.root / "candidates/Hetorquevirus" / name).exists()
            continue
        assert name in bundle["files"]
        assert "candidates/Hetorquevirus/" + name in result["changed_files"]
    accepted = registered.src / "db_Hetorquevirus-NA/Hetorquevirus-hominid1/XY123457.fasta"
    assert accepted.is_file()
    assert list(read_fasta(accepted))[0][1] == first_orf
    assert not list(registered.src.glob("db_*/*/XY123456.fasta"))


def test_first_update_even_with_empty_input_advances_only_once(registered, tmp_path):
    from scanellome_db.acquisition import collect
    from test_partial_collection import Client

    have_tools()
    repo, genus = registered, "Betatorquevirus"
    first = candidate_cycle(repo, ["beta"], tmp_path / "initial", version="2026.1", refresh_only=True)
    assert first["exports"][0]["generation"] == 0
    start = load_candidate(repo, genus)
    for i in range(2):
        inputs = tmp_path / f"empty-{i}"
        collect(repo, ["beta"], inputs, client=Client({}))
        cycle = candidate_cycle(repo, ["beta"], tmp_path / f"update-{i}", input=inputs)
        assert cycle["status"] == "ready", cycle
        current = load_candidate(repo, genus)
        assert current["state"]["generation"] == 1
        assert current["state"]["parent_state_sha256"] == start["state_sha256"]
        if i == 0:
            assert cycle["exports"][0]["changed"]
            first_digest = current["state_sha256"]
        else:
            assert not cycle["exports"][0]["changed"]
            assert current["state_sha256"] == first_digest
    reset = candidate_cycle(repo, ["beta"], tmp_path / "new-release", version="2026.2", refresh_only=True)
    assert reset["exports"][0]["generation"] == 0
    assert load_candidate(repo, genus)["state"]["parent_state_sha256"] == first_digest


def test_checkpoint_and_final_candidate_share_one_update_number(registered, tmp_path):
    from scanellome_db.candidate_state import GenerationBase, snapshot_files

    have_tools()
    repo, genus = registered, "Hetorquevirus"
    candidate_cycle(repo, ["he"], tmp_path / "init", version="2026.1", refresh_only=True)
    before = load_candidate(repo, genus)
    base = GenerationBase.capture(before)
    def write(previous, note, version, update):
        files = previous["files"]
        review = json.loads(files["review.json"])
        review["test_event"] = note
        saved, changed = snapshot_files(repo, genus, files["representatives.fasta"],
            json.loads(files["members.json"]), review, {}, version=version,
            counts=before["state"]["counts"], previous=previous, generation_base=base, update=update)
        assert changed
        return {"files": saved, "state": json.loads(saved["state.json"])}

    checkpoint = write(before, "intermediate", "2026.1", False)
    final = write(checkpoint, "final", "2026.1", True)
    assert final["state"]["generation"] == 1
    assert final["state"]["parent_state_sha256"] == before["state_sha256"]
    base = GenerationBase("2026.1", 12, "a" * 64)
    assert write(final, "next", "2026.1", True)["state"]["generation"] == 13
    assert write(final, "init", "2026.2", False)["state"]["generation"] == 0
    assert write(final, "direct", "2026.2", True)["state"]["generation"] == 1
