import json

import pytest

from scanellome_db.candidate_actions import allowed_path
from scanellome_db.candidate_annotations import empty_annotations
from scanellome_db.candidate_cycle import _persist_unclassified, _sample_batches
from scanellome_db.candidate_state import (
    empty_review, install_candidate, load_candidate, sample_file, sha, snapshot_files,
)

GENUS = "Hetorquevirus"
SAMPLE = dict(source_host="human", country="Switzerland", collection_date="2026-01")


def snapshot(repo, previous=None, **options):
    return snapshot_files(repo, GENUS, b"", {}, empty_review(GENUS), {}, version="2026.1",
                          counts={}, previous=previous, **options)


def test_samples_follow_destination_and_review_not_source():
    samples = {f"AC00{i}.1": SAMPLE for i in range(1, 5)}
    queued = {GENUS: [{"accession": "AC002"}], "Unclassified": [{"accession": "AC003"}]}
    by_genus = _sample_batches(samples, {"AC001": "Alphatorquevirus"}, queued)
    assert by_genus == {"Alphatorquevirus": {"AC001.1": SAMPLE}, GENUS: {"AC002.1": SAMPLE},
                        "Unclassified": {"AC003.1": SAMPLE}}


def test_versioned_samples_persist_across_annotations_and_refreshes(repo):
    legacy, _ = snapshot(repo, samples={})
    assert "samples.json" not in legacy and "samples_sha256" not in json.loads(legacy["state.json"])
    samples = {"XY123456.1": SAMPLE}
    files, changed = snapshot(repo, samples=samples)
    assert changed
    installed = install_candidate(repo, GENUS, files, expected_state_hash=None)
    assert installed["state"]["samples_sha256"] == sha(files["samples.json"])
    assert snapshot(repo, installed, samples=samples) == (files, False)
    updated, changed = snapshot(repo, installed, annotations=empty_annotations(GENUS))
    assert changed and updated["samples.json"] == files["samples.json"]
    revised = dict(SAMPLE, collection_date="2026")
    refreshed, _ = snapshot(repo, installed, samples={"XY123456.1": revised, "XY123456.2": revised})
    assert json.loads(refreshed["samples.json"]) == {**samples, "XY123456.2": revised}
    target = repo.root / "candidates" / GENUS / "samples.json"
    target.write_bytes(b"{}")
    with pytest.raises(ValueError, match="checksum mismatch: samples.json"):
        load_candidate(repo, GENUS)
    target.unlink()
    with pytest.raises(ValueError, match="Missing regular candidate file: samples.json"):
        load_candidate(repo, GENUS)


def test_storage_validates_samples_and_scopes_commit_paths(repo):
    with pytest.raises(ValueError, match="sample metadata"):
        snapshot(repo, samples={"XY123456.1": dict(SAMPLE, extra="unknown")})
    for name in (GENUS, "Unclassified"):
        assert allowed_path(f"candidates/{name}/samples.json")
        assert not allowed_path(f"candidates/{name}/sequences/samples.json")
    assert not allowed_path("candidates/other/samples.json")
    assert not allowed_path("src/samples.json")


def test_fill_missing_isolate_on_first_revisit_only():
    key = "XY123456.1"
    legacy = json.dumps({key: SAMPLE})
    incoming = dict(SAMPLE, source_host="Changed", collection_date="2013", country="Spain", isolate="ABC 7")
    enriched = sample_file(legacy, {key: incoming})
    assert json.loads(enriched) == {key: dict(SAMPLE, isolate="ABC 7")}
    assert sample_file(enriched, {key: dict(incoming, isolate="XYZ")}) == enriched
    assert json.loads(sample_file(legacy, {key: dict(incoming, isolate="NA")})) == {key: SAMPLE}


def test_unclassified_review_samples_survive_a_second_download(repo):
    for version in (1, 2):
        observation = dict(accession="XY123456", sequence="ATGC", reasons=["manual_review"], origin="test")
        _persist_unclassified(repo, [observation], {f"XY123456.{version}": SAMPLE})
    path = repo.root / "candidates/Unclassified/samples.json"
    assert json.loads(path.read_bytes()) == {"XY123456.1": SAMPLE, "XY123456.2": SAMPLE}
