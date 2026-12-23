"""Regression coverage for 2026.2 GROUP aliases and the one-time metadata retry."""

import json

import pytest

from scanellome_db import acquisition, pipeline, representatives
from scanellome_db.candidate_annotations import empty_annotations, normalize_candidate_group, published_compatible
from scanellome_db.candidate_cycle import _persist_unclassified, candidate_cycle
from scanellome_db.candidate_state import load_candidate
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.core import read_fasta, read_ictv, write_fasta
from scanellome_db.genus_queue import GROUP_ORIGIN, metadata_routes
from scanellome_db.metadata import SPECIES_METADATA, annotation, canonical_group, prior
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import Entry, encode, migrate_bytes, parse, refresh_json
from test_no_hit_review import ACC, QUERY


def test_group_alias_is_limited_to_two_ungrouped_genera():
    for genus in GENERA.values():
        expected = "n/a" if genus in {"Hetorquevirus", "Sadetorquevirus"} else genus
        assert canonical_group(genus, genus) == expected
        for label in ("n/a", "A", "NA", "other"):
            assert canonical_group(genus, label) == label


@pytest.mark.parametrize("genus", ["Hetorquevirus", "Sadetorquevirus"])
def test_mixed_legacy_groups_do_not_mask_real_conflicts(repo, genus):
    path = repo.fasta / f"{genus}_2025.3.fasta"
    (header, sequence), = read_fasta(path)
    legacy = header.replace("GROUP=n/a", "GROUP=" + genus)
    second = ACC + "," + header.split(",", 1)[1]
    write_fasta(path, [(legacy, sequence), (second, QUERY)])
    before = path.read_bytes()
    _, records, metadata = prior(repo, genus)
    row = dict(genus=genus, database=f"db_{genus}-NA", species=genus + "-hominid1",
               accession="XY123457", host="Homo sapiens")
    ictv = read_ictv(repo.src)
    label, issue = annotation(row, metadata, ictv)
    assert not issue and ",GROUP=n/a," in label
    assert path.read_bytes() == before and records[legacy.split(",")[0]][0] == legacy
    assert annotation(row, {}, ictv)[1] == SPECIES_METADATA
    assert annotation(row, metadata, {})[1] == "missing_ictv_status"
    assert annotation(row, metadata, {row["species"]: False})[1] == "ictv_conflict"
    write_fasta(path, [(legacy, sequence), (second.replace("GROUP=n/a", "GROUP=B"), QUERY)])
    assert annotation(row, prior(repo, genus)[2], ictv)[1] == SPECIES_METADATA


@pytest.fixture
def held(repo):
    entries = parse(migrate_bytes(repo.root))
    entries[ACC] = Entry("deferred", SPECIES_METADATA, False, False, "apply")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    refresh_json(repo.src)
    _persist_unclassified(repo, [
        dict(accession=ACC, sequence=seq, reasons=[SPECIES_METADATA], origin=GROUP_ORIGIN,
             kind=kind, header=header)
        for kind, header, seq in [("download", ACC + ".1", "AAA" + QUERY + "AAA"), ("orf1", ACC, QUERY)]
    ])
    return repo.root / "candidates" / UNCLASSIFIED / "review.json"


@pytest.mark.parametrize("change", [
    {"origins": ["a" * 64]}, {"origins": [GROUP_ORIGIN, "a" * 64]},
    {"status": "rejected"}, {"reasons": [SPECIES_METADATA, "host_unverified"]},
    {"prior_holds": [{}]}, {"resolution": {"action": "exclude"}}, {"kinds": ["download", "orf1"]},
])
def test_retry_requires_two_untouched_original_observations(repo, held, change):
    entries = parse(repo.history.read_bytes())
    assert metadata_routes(repo.root, entries) == {ACC: UNCLASSIFIED}
    ledger = json.loads(held.read_bytes())
    next(iter(ledger["records"].values())).update(change)
    held.write_text(json.dumps(ledger))
    assert not metadata_routes(repo.root, entries)


def test_retry_requires_verified_files_and_automatic_deferred_entry(repo, held):
    for entry in (Entry("deferred", SPECIES_METADATA, False, False, "manual"),
                  Entry("deferred", SPECIES_METADATA, True, True, "apply"),
                  Entry("deferred", "missing_ictv_status", False, False, "apply")):
        assert not metadata_routes(repo.root, {ACC: entry})
    row = next(iter(json.loads(held.read_bytes())["records"].values()))
    (held.parent / row["sequence_file"]).write_bytes(b"changed")
    with pytest.raises(ValueError, match="Unverified metadata hold"):
        CurationPolicy.load(repo.curation)


def collect_snapshot(repo, tmp_path, monkeypatch):
    class Client:
        def search(self, source, term):
            assert source == UNCLASSIFIED
            ids = [ACC + ".1"] if term == ACC + "[ACCN]" else []
            return ids, dict(count=len(ids), query_translation=term)

    def fetch(client, ids, *, annotations, samples):
        assert ids == [ACC + ".1"]
        key, = ids
        samples[key] = dict(source_host="Homo sapiens", country="NA", collection_date="NA")
        annotations[key] = ("eligible", "no_orf1_annotation", "")
        return {key: "AAA" + QUERY + "AAA"}, {key: "Homo_sapiens"}

    monkeypatch.setattr(acquisition, "fetch", fetch)
    snapshot = tmp_path / "input"
    info = acquisition.collect(repo, [UNCLASSIFIED], snapshot, client=Client())
    assert info["genus_queue"] == {ACC: UNCLASSIFIED} and not info["retry_no_hit"]
    return snapshot


@pytest.mark.parametrize("invalid", [{"schema": "scanellome-input-v1"}, {"orf1": True}])
def test_metadata_retry_rejects_unscreened_or_orf_only_snapshot(repo, held, tmp_path, monkeypatch, invalid):
    snapshot = collect_snapshot(repo, tmp_path, monkeypatch)
    manifest = snapshot / "snapshot.json"
    manifest.write_text(json.dumps(json.loads(manifest.read_bytes()) | invalid))
    with pytest.raises(ValueError, match="metadata retry requires a screened NCBI download"):
        acquisition.load_snapshot(repo, snapshot, CurationPolicy.load(repo.curation))


@pytest.mark.parametrize("conflict", [False, True])
def test_metadata_retry_transaction(repo, held, tmp_path, monkeypatch, conflict):
    genus = GENERA["he"]
    species = genus + "-hominid1"
    path = repo.fasta / f"{genus}_2025.3.fasta"
    path.write_text(path.read_text().replace("GROUP=n/a", "GROUP=" + ("B" if conflict else genus)))
    before = path.read_bytes()
    keys = set(json.loads(held.read_bytes())["records"])
    snapshot = collect_snapshot(repo, tmp_path, monkeypatch)

    def extract(rows, src, output, threads):
        write_fasta(output / "ORF1_candidates.fasta", [(ACC, QUERY)])
        return [(ACC, QUERY)], []

    def classify(self, acc, seq, source):
        assert (acc, source) == (ACC, UNCLASSIFIED)
        return {species: (92, "AC000003", 92, 100)}, species, "single_species", [], []

    monkeypatch.setattr(pipeline, "extract_orfs", extract)
    monkeypatch.setattr(pipeline.Classifier, "decide", classify)
    which = representatives.shutil.which
    monkeypatch.setattr(representatives.shutil, "which",
                        lambda name: __file__ if name in {"cd-hit-est", "cd-hit-est-2d"} else which(name))
    monkeypatch.setattr(representatives, "cluster",
                        lambda records, *a, **kw: (dict(records), {} if kw.get("protected") else {k: k for k in records}))
    out = tmp_path / "cycle"
    result = candidate_cycle(repo, [UNCLASSIFIED], out, input=snapshot, threads=1, version="2026.2")
    assert result["status"] == "ready", result
    assert path.read_bytes() == before
    assert set(json.loads((out / "review/run.json").read_bytes())["metadata_retries"]) == {ACC}
    rows = json.loads(held.read_bytes())["records"]
    assert len(rows) == 2 and set(rows) == keys
    entry = parse(repo.history.read_bytes())[ACC]
    assert not CurationPolicy.load(repo.curation).genus_queue
    if conflict:
        assert entry.status == "deferred" and entry.reason == SPECIES_METADATA
        assert not entry.in_database
        for row in rows.values():
            assert row["status"] == "open" and row["reasons"] == [SPECIES_METADATA]
            previous, = row["prior_holds"]
            assert previous["origins"] == [GROUP_ORIGIN]
            assert previous["resolution"]["action"] == "retry_metadata"
    else:
        assert entry.status == "integrated" and entry.in_database
        assert all(r["status"] == "superseded" and r["resolution"]["action"] == "retry_metadata"
                   for r in rows.values())
        data = load_candidate(repo, genus)["files"]["all_sequences.fasta"]
        assert data.count(f">{ACC},GENUS={genus},GROUP=n/a,".encode()) == 1
    assert candidate_cycle(repo, [UNCLASSIFIED], out, input=snapshot, threads=1, version="2026.2") == result
    assert json.loads(held.read_bytes())["records"] == rows


@pytest.mark.parametrize("alias", ["he", "sade"])
def test_retained_headers_are_normalized_once(repo, tmp_path, alias):
    genus = GENERA[alias]
    path = repo.fasta / f"{genus}_2025.3.fasta"
    expected = path.read_bytes()
    legacy = expected.replace(b",GROUP=n/a,", f",GROUP={genus},".encode())
    path.write_bytes(legacy)
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    for run in ("first", "second"):
        result = candidate_cycle(repo, [alias], tmp_path / run, version="2026.2", refresh_only=True)
        assert result["status"] == "ready", result
        if run == "second":
            assert not result["changed_files"]
        bundle = load_candidate(repo, genus)
        for name in ("representatives.fasta", "all_sequences.fasta"):
            assert bundle["files"][name] == expected
        assert (repo.root / f"candidates/{genus}_2026.2.fasta").read_bytes() == expected
        assert path.read_bytes() == legacy


@pytest.mark.parametrize("genus", [GENERA["he"], GENERA["sade"]])
def test_group_correction_does_not_authorize_other_changes(repo, genus):
    (header, seq), = read_fasta(repo.fasta / f"{genus}_2025.3.fasta")
    original = (header.replace("GROUP=n/a", "GROUP=" + genus), seq)
    key = header.split(",")[0]
    ledger = empty_annotations(genus)
    assert published_compatible(key, original, (header, seq), ledger)
    assert not published_compatible(key, original, (header.replace("GROUP=n/a", "GROUP=B"), seq), ledger)
    assert not published_compatible(key, original, (header, seq[:-3]), ledger)
    assert not published_compatible(key, original, (header.replace("hominid1", "hominid2"), seq), ledger)


def test_candidate_group_keeps_other_headers_intact(repo):
    for genus in GENERA.values():
        (header, sequence), = read_fasta(repo.fasta / f"{genus}_2025.3.fasta")
        assert normalize_candidate_group((header, sequence)) == (header, sequence)
