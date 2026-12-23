"""Transition to ORF1-only FASTAs with digest-checked source metadata."""

from copy import deepcopy
import json

import pytest

from scanellome_db import review_privacy
from scanellome_db.candidate_state import (
    empty_review, install_candidate, json_bytes, load_candidate, metadata_only,
    observe_review, review_table, sha, snapshot_files,
)
from scanellome_db.config import UNCLASSIFIED
from scanellome_db.genus_queue import GROUP_ORIGIN, metadata_routes
from scanellome_db.metadata import SPECIES_METADATA
from scanellome_db.registry import Entry
from scanellome_db.review_privacy import migrate, minimize, obsolete_downloads

GENUS = "Hetorquevirus"
ACC = "XX123456"


def observe(review, files, kind="download", sequence="ACGTA", acc=ACC):
    return observe_review(review, files, accession=acc, sequence=sequence, kind=kind,
                          header=acc + (".1" if kind == "download" else ""),
                          reasons=[SPECIES_METADATA], origin=GROUP_ORIGIN)


def legacy(repo, genus):
    """Build a checksum-verified old ledger. Only Unclassified has a paired ORF1."""
    review, files = empty_review(genus), {}
    key = observe(review, files)
    if genus == UNCLASSIFIED:
        observe(review, files, "orf1", "CGT")
    else:
        bundle, _ = snapshot_files(repo, genus, b"", {}, empty_review(genus), {}, version="2026.2",
                                   counts=dict(representatives=0, open_review=1))
        files.update(bundle)
    files["review.json"] = json_bytes(review)
    files["review.tsv"] = review_table(review)
    if genus == UNCLASSIFIED:
        for name, raw in files.items():
            target = repo.root / "candidates" / genus / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(raw)
    else:
        state = json.loads(files["state.json"])
        state.update(review_sha256=sha(files["review.json"]), review_tsv_sha256=sha(files["review.tsv"]))
        files["state.json"] = json_bytes(state)
        install_candidate(repo, genus, files, expected_state_hash=None)
    return key, files


def test_current_downloads_become_metadata_without_changing_review_ids(repo):
    key, files = legacy(repo, GENUS)
    ukey, pending = legacy(repo, UNCLASSIFIED)
    before = load_candidate(repo, GENUS)
    totals = {GENUS: 1, UNCLASSIFIED: 1}
    assert migrate(repo) == totals
    assert load_candidate(repo, GENUS)["files"] == files
    assert migrate(repo, apply=True) == totals
    now = load_candidate(repo, GENUS)
    assert now["state"]["generation"] == before["state"]["generation"] + 1
    assert now["state"]["parent_state_sha256"] == before["state_sha256"]
    assert now["state"]["counts"] == before["state"]["counts"]
    for genus, row_id, old in [(GENUS, key, files), (UNCLASSIFIED, ukey, pending)]:
        folder = repo.root / "candidates" / genus
        new = json.loads((folder / "review.json").read_bytes())
        original = json.loads(old["review.json"])
        assert new["records"].keys() == original["records"].keys()
        row = new["records"][row_id]
        assert metadata_only(row_id, row) and row["sequence_length"] == 5 and row["headers"] == [ACC + ".1"]
        assert not (folder / original["records"][row_id]["sequence_file"]).exists()
        assert (folder / "review.tsv").read_bytes() == review_table(new)
        for other in new["records"].keys() - {row_id}:
            name = new["records"][other]["sequence_file"]
            assert (folder / name).read_bytes() == old[name]
            assert new["records"][other] == original["records"][other]
    assert migrate(repo, apply=True) == {}


def test_one_time_metadata_retry_keeps_exact_accession_version(repo):
    key, _ = legacy(repo, UNCLASSIFIED)
    entries = {ACC: Entry("deferred", SPECIES_METADATA, False, False, "apply")}
    assert metadata_routes(repo.root, entries) == {ACC: UNCLASSIFIED}
    assert migrate(repo, apply=True) == {UNCLASSIFIED: 1}
    assert metadata_routes(repo.root, entries) == {ACC: UNCLASSIFIED}
    path = repo.root / "candidates" / UNCLASSIFIED / "review.json"
    bad = json.loads(path.read_bytes())
    bad["records"][key]["sequence_sha256"] = "0" * 64
    path.write_bytes(json_bytes(bad))
    with pytest.raises(ValueError, match="metadata"):
        metadata_routes(repo.root, entries)


def test_merged_shared_and_historical_orf1_files_are_preserved():
    review, files = empty_review(GENUS), {}
    key = observe(review, files)
    other = observe(review, files, kind="orf1", acc="XY123456")
    old = observe(review, files, sequence="ACT", acc="XZ123456")
    review["records"][old]["prior_holds"] = [{"kinds": ["orf1"]}]
    original = files.copy()
    assert not minimize(review, files)
    assert files == original
    assert metadata_only(key, review["records"][key])
    assert not metadata_only(other, review["records"][other])
    assert not metadata_only(old, review["records"][old])
    assert observe(review, files, kind="orf1") == key
    assert not minimize(review, files)
    assert files == original and review["records"][key]["kinds"] == ["download", "orf1"]
    assert not metadata_only(key, review["records"][key])


def test_repeated_raw_download_does_not_restore_the_file_or_reopen_review():
    review, files = empty_review(GENUS), {}
    key = observe(review, files)
    review["records"][key].update(status="rejected", resolution={"action": "exclude"})
    assert minimize(review, files) and not files
    original = deepcopy(review)
    assert observe(review, files) == key
    assert minimize(review, files) and not files and review == original
    row = review["records"][key]
    for bad in [{"sequence_length": 0}, {"kinds": ["orf1"]}, {"sequence_file": "x"},
                {"file_sha256": "f" * 64}, {"sequence_sha256": "f" * 64}]:
        with pytest.raises(ValueError):
            metadata_only(key, row | bad)


def test_migration_preflights_all_downloads_and_rolls_back_failures(repo, monkeypatch):
    _, named = legacy(repo, GENUS)
    key, pending = legacy(repo, UNCLASSIFIED)
    folder = repo.root / "candidates" / UNCLASSIFIED
    path = folder / json.loads(pending["review.json"])["records"][key]["sequence_file"]
    original = path.read_bytes()
    path.write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="Unverified"):
        migrate(repo, apply=True)
    assert load_candidate(repo, GENUS)["files"] == named and path.read_bytes() == b"corrupt"
    path.write_bytes(original)
    atomic = review_privacy.atomic_bytes

    def fail_once(target, contents):
        if target == folder / "review.tsv":
            raise OSError("simulated")
        atomic(target, contents)

    monkeypatch.setattr(review_privacy, "atomic_bytes", fail_once)
    with pytest.raises(OSError, match="simulated"):
        migrate(repo, apply=True)
    assert load_candidate(repo, GENUS)["files"] == named
    assert all((folder / name).read_bytes() == raw for name, raw in pending.items())


def test_pages_cleanup_only_verified_downloads(tmp_path):
    review, files = empty_review(GENUS), {}
    key = observe(review, files)
    name = review["records"][key]["sequence_file"]
    prefix = "candidates/" + GENUS.lower() + "/"
    path = tmp_path / (prefix + name)
    path.parent.mkdir(parents=True)
    path.write_bytes(files[name])
    minimize(review, files)
    publication = {prefix + "review.json": json_bytes(review)}
    assert obsolete_downloads(tmp_path, publication) == {prefix + name}
    assert not obsolete_downloads(tmp_path, {})
    assert not obsolete_downloads(tmp_path, publication | {prefix + name: path.read_bytes()})
    path.write_bytes(b">different\nACGTA\n")
    with pytest.raises(ValueError, match="changed"):
        obsolete_downloads(tmp_path, publication)


def _published_orf(tmp_path, shared=False):
    prefix = "candidates/" + GENUS.lower() + "/"
    review, files = empty_review(GENUS), {}
    key = observe(review, files, kind="orf1")
    name = review["records"][key]["sequence_file"]
    if shared:
        observe(review, files, kind="orf1", acc="XY123456")
    previous = json_bytes(review)
    state = dict(schema="scanellome-candidate-state-v1", genus=GENUS, target_version="2026.2",
                 generation=5, review_sha256=sha(previous))
    folder = tmp_path / prefix
    (folder / "sequences").mkdir(parents=True)
    (folder / name).write_bytes(files[name])
    (folder / "review.json").write_bytes(previous)
    (folder / "state.json").write_bytes(json_bytes(state))
    del review["records"][key]
    updated = json_bytes(review)
    new = dict(state, generation=6, parent_state_sha256=sha(json_bytes(state)), review_sha256=sha(updated))
    return prefix + name, {prefix + "review.json": updated, prefix + "state.json": json_bytes(new)}


def test_pages_retire_only_orfs_removed_from_a_replaced_state(tmp_path):
    name, publication = _published_orf(tmp_path)
    path = tmp_path / name
    other = path.with_name("0" * 64 + ".fasta")
    other.write_bytes(path.read_bytes())
    assert not obsolete_downloads(tmp_path, {})
    for partial in publication.items():
        assert not obsolete_downloads(tmp_path, dict([partial]))
    assert not obsolete_downloads(tmp_path, publication | {name: path.read_bytes()})
    assert obsolete_downloads(tmp_path, publication) == {name}
    assert path.is_file() and other.is_file()
    path.write_bytes(b">different\nACGTA\n")
    with pytest.raises(ValueError, match="changed"):
        obsolete_downloads(tmp_path, publication)


def test_pages_preserve_shared_orf_after_one_accession_is_removed(tmp_path):
    _, publication = _published_orf(tmp_path, shared=True)
    assert not obsolete_downloads(tmp_path, publication)


@pytest.mark.parametrize("side", ["old", "new"])
def test_pages_do_not_retire_orfs_with_mismatched_ledgers(tmp_path, side):
    name, publication = _published_orf(tmp_path)
    ledger = "candidates/" + GENUS.lower() + "/review.json"
    if side == "old":
        (tmp_path / ledger).write_bytes((tmp_path / ledger).read_bytes() + b" ")
    else:
        publication[ledger] += b" "
    with pytest.raises(ValueError, match="Unverified replacement"):
        obsolete_downloads(tmp_path, publication)
    assert (tmp_path / name).is_file()
