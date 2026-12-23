"""Retain direct 91% coverage when a curator changes a representative."""

import json
from pathlib import Path
import shutil
import uuid

import pytest

from scanellome_db.candidate_annotations import (
    REQUEST_DIRECTORY, REQUEST_SCHEMA, annotation_context, apply_requests,
)
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.nt_direct import measure
from scanellome_db.registry import migrate_bytes

GENUS = "Memtorquevirus"
CHOSEN, FIRST, SECOND, OTHER = "XY123456", "XY123457", "XY123458", "XY123459"


def _covered(left, right):
    matches, columns = measure(left, right)
    return matches * 100 >= columns * 91


@pytest.mark.parametrize("existing,annotated", [(False, False), (True, False), (False, True)])
def test_replacement_keeps_direct_coverage_after_refresh(repo, tmp_path, existing, annotated):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    (old, original), = read_fasta(next(folder.glob("*.fasta")))
    # Two disjoint blocks in the fixture's repeated CAA codons.
    chosen = original.replace("CAA" * 95, "CAG" * 95, 1)
    pair = original[:600] + "CAG" * 110 + original[930:]
    assert _covered(original, chosen) and _covered(original, pair)
    assert not _covered(chosen, pair)
    sequences = {CHOSEN: chosen, FIRST: pair, SECOND: pair}
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    if existing:
        other = pair[:1200] + "CAG" * 125 + pair[1575:]
        assert _covered(other, pair) and not _covered(other, original)
        sequences[OTHER] = other
        (header, _), = read_fasta(published)
        write_fasta(published, [(header, original), (header.replace(old, OTHER, 1), other)])
    baseline = published.read_bytes()
    for key, sequence in sequences.items():
        write_fasta(folder / f"{key}.fasta", [(key, sequence)])
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    result = candidate_cycle(repo, ["mem"], tmp_path / "initial", refresh_only=True, version="2026.2")
    assert result["status"] == "ready", result
    before = load_candidate(repo, GENUS)
    cluster = annotation_context(GENUS, before)["clusters"][old]
    assert set(cluster["members"]) == {old, CHOSEN, FIRST, SECOND}
    path = repo.root / REQUEST_DIRECTORY / f"{GENUS}.json"
    path.parent.mkdir(parents=True)
    if annotated:
        path.write_text(json.dumps(dict(
            schema=REQUEST_SCHEMA, genus=GENUS, request_id=str(uuid.uuid4()),
            base_state_sha256=before["state_sha256"], edits=[dict(
                field="GENOTYPE", representative=old, value="A2", cluster_sha256=cluster["cluster_sha256"])])))
        assert apply_requests(repo, tmp_path / "annotated")["requests"][0]["status"] == "applied"
        before = load_candidate(repo, GENUS)
        cluster = annotation_context(GENUS, before)["clusters"][old]
    path.write_text(json.dumps(dict(
        schema=REQUEST_SCHEMA, genus=GENUS, request_id=str(uuid.uuid4()),
        base_state_sha256=before["state_sha256"], edits=[dict(
            field="REPRESENTATIVE", representative=old, value=CHOSEN,
            reason="Review of the aligned ORF1", cluster_sha256=cluster["cluster_sha256"])],
    )))
    saved = apply_requests(repo, tmp_path / "saved")
    assert saved["status"] == "ready" and saved["requests"][0]["status"] == "applied", saved
    current = load_candidate(repo, GENUS)
    clusters = annotation_context(GENUS, current)["clusters"]
    assert set(clusters[CHOSEN]["members"]) == {old, CHOSEN}
    extra, = set(clusters) - {CHOSEN}
    assert extra in ({OTHER} if existing else {FIRST, SECOND})
    assert set(clusters[extra]["members"]) == {extra, FIRST, SECOND}
    assert current["state"]["counts"]["representatives"] == 2
    files = current["files"]
    assert files["all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    if annotated:
        rules = json.loads(files["annotations.json"])
        assert set(rules["rules"]) == {CHOSEN, extra}
        assert rules["applied"][SECOND]["representative"] == extra
        assert rules["applied"][old]["representative"] == CHOSEN
        assert not rules["conflicts"]
    report = saved["requests"][0]["swap"]
    assert report == dict(old=old, new=CHOSEN, additional=[] if existing else [extra],
                          checked=4, redirected=2 if existing else 0, representatives=2)
    change = json.loads(files["review.json"])["representative_swaps"][-1]
    assert set(change["assignments"]) == {old, CHOSEN, FIRST, SECOND}
    assert all(v["matches"] * 100 >= v["columns"] * 91 for v in change["assignments"].values())
    assert change["direct_nt_coverage"][FIRST]["matches"] * 100 < change["direct_nt_coverage"][FIRST]["columns"] * 91
    output = Path(saved["exports"][0]["export"])
    manifest = json.loads((output / "run.json").read_text())
    assert set(manifest["candidate_tree"]["representatives"]) == set(clusters)
    assert manifest["summary"] == dict(
        genus=GENUS, all_sequences=len(sequences) + 1, previous_representatives=2 if existing else 1,
        final_representatives=2, added_representatives=1 if existing else 2, removed_representatives=1,
    )
    name = f"{GENUS}_2026.2.fasta"
    assert (output / name).read_bytes() == files["representatives.fasta"]
    assert (repo.root / "candidates" / name).read_bytes() == files["representatives.fasta"]
    assert (output / "candidate_sequences.fasta").read_bytes() == files["all_sequences.fasta"]
    result = candidate_cycle(repo, ["mem"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    refreshed = load_candidate(repo, GENUS)
    assert annotation_context(GENUS, refreshed)["clusters"] == clusters
    assert refreshed["state"]["counts"]["representatives"] == 2
    assert published.read_bytes() == baseline


def test_threshold_is_inclusive_without_rounding():
    from scanellome_db.representative_coverage import covers
    assert covers((91, 100))
    assert not covers((90999, 100000))


def test_deterministic_extra_selection_and_no_transitive_coverage(tmp_path, monkeypatch):
    from scanellome_db import representative_coverage as rec
    ids = set("ABCDE")
    rows = {key: (key, key * 100) for key in ids}
    members = {key: {"sequence_sha256": key} for key in ids}
    def pair(a, b):
        return (91 if a[0] + b[0] in {"AB", "CD", "DE"} else 90), 100
    monkeypatch.setattr(rec, "measure", pair)
    # D can directly cover both C and E, but C cannot cover E through D.
    result = rec.plan(tmp_path, GENUS, rows, members, ids, "B", set(), set("CDE"))
    assert result["additional_representatives"] == ["D"]
    assert {k: v["representative"] for k, v in result["assignments"].items()} == dict(
        A="B", B="B", C="D", D="D", E="D")
    result = rec.plan(tmp_path, GENUS, rows, members, ids, "B", set(), set("CE"))
    assert result["additional_representatives"] == ["C", "E"]
    assert result["assignments"]["D"]["representative"] == "C"
    with pytest.raises(ValueError, match="91% NT"):
        rec.plan(tmp_path, GENUS, rows, members, ids, "B", set(), {"C"})


def test_direct_identity_ties_use_accession_and_closest_existing_wins(tmp_path, monkeypatch):
    from scanellome_db import representative_coverage as rec
    rows = {k: (k, k * 100) for k in "ABCDEF"}
    members = {k: {"sequence_sha256": k} for k in rows}
    def pair(a, b):
        return {"AB": 91, "CD": 95, "CE": 96, "CF": 96}.get(a[0] + b[0], 88), 100
    monkeypatch.setattr(rec, "measure", pair)
    plan = rec.plan(tmp_path, GENUS, rows, members, set("ABC"), "B", {"F", "D", "E"}, {"C"})
    assert not plan["additional_representatives"]
    assert plan["assignments"]["C"] == dict(representative="E", matches=96, columns=100)
    assert plan["direct_nt_coverage"]["C"] == dict(matches=88, columns=100)
