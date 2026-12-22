"""Offline checks for the portable cache and missing-pair batches."""
import csv
import json
from pathlib import Path
import shutil

import pytest

from scanellome_db import align, identities, identity_fill as fill, identity_store as store
from scanellome_db.candidate_actions import git
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import (
    empty_review, install_candidate, json_bytes, load_candidate, sha, snapshot_files, tree_groups,
)
from scanellome_db.config import GENERA
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.registry import migrate_bytes, refresh_json
from scanellome_db.representative_review import fasta_bytes
from test_candidate_links_2026_2 import sequence

G = GENERA["beta"]
A, B, C, D, E, NA = [f"XY23456{i}" for i in range(6)]


def example(repo, changed=False, relabel=False):
    leaders = {A: A, B: A, C: C, D: D, E: D, NA: NA}
    rows, members = {}, {}
    for i, (key, group) in enumerate(zip(leaders, ["G", "G", "G", "K", "K", "n/a"])):
        sp = 2 if key == C else 1
        if relabel and key == B:
            sp = 3
        seq = sequence(20 if changed and key == A else i)
        header = (f"{key},GENUS={G},GROUP={group},SPECIES={G}_homin{sp},"
                  "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True")
        rows[key] = (header, seq)
        members[key] = dict(status="eligible", representative=leaders[key], sequence_sha256=sha(seq.encode()))
    members[B]["link_review"] = True
    reps = {k: rows[k] for k in leaders if k == leaders[k]}
    fasta = fasta_bytes(rows)
    desc = dict(schema="scanellome-candidate-tree-snapshot-v1", fasta="candidate_sequences.fasta",
                sha256=sha(fasta), representatives=sorted(reps), published_representatives=sorted(reps),
                published_fasta_sha256=sha(fasta_bytes(reps)), groups=tree_groups(rows.values()))
    tree = {"tree_snapshot.json": json_bytes(desc), "all_sequences.fasta": fasta}
    old = load_candidate(repo, G)
    counts = dict(representatives=len(reps), eligible_sequences=len(rows), tree_sequences=len(rows), open_review=0)
    files, _ = snapshot_files(repo, G, fasta_bytes(reps), members, empty_review(G), {}, version="2026.2",
                              counts=counts, previous=old, tree_files=tree)
    install_candidate(repo, G, files, expected_state_hash=old["state_sha256"] if old else None)
    return files


def read(repo):
    return list(store.iter_rows(repo.root, G, store.read_index(repo.root, G)))


def test_group_only_backfill_resume_and_query_in_either_direction(repo, tmp_path, monkeypatch, capsys):
    original = example(repo)
    monkeypatch.setattr(store, "PAGE", 2)
    monkeypatch.setattr(store, "REPORT", 2)
    first = fill.fill(repo.root, G, "", "representatives", 20, tmp_path / "first")
    assert (first["expected"], first["computed"], first["remaining"]) == (1, 1, 0)
    assert read(repo)[0][:2] == (A, C)
    shutil.rmtree(repo.root / "work")
    second = fill.fill(repo.root, G, "", "all", 1, tmp_path / "second")
    assert (second["expected"], second["computed"], second["remaining"], second["reused"]) == (4, 1, 2, 1)
    third = fill.fill(repo.root, G, "", "all", 5, tmp_path / "third")
    assert third["computed"] == 2 and third["remaining"] == 0 and third["report_parts"] == 2
    assert (tmp_path / "third/index-002.html").is_file()
    assert {r[:2] for r in read(repo)} == {(A, B), (A, C), (B, C), (D, E)}
    assert all(row[2] == row[3] and row[2] != "n/a" for row in read(repo))
    assert all((r[-1] == "incomplete_panel") == (B in r[:2]) for r in read(repo))
    assert load_candidate(repo, G)["files"] == original
    before = store.read_index(repo.root, G)
    monkeypatch.setattr(fill, "_open_matrix", lambda *_: pytest.fail("Unnecessary recalculation"))
    same = fill.fill(repo.root, G, "g", "all", 2, tmp_path / "same")
    assert same["report_pairs"] == 3 and same["computed"] == 0 and same["pair_count"] == 4
    assert before == store.read_index(repo.root, G)
    out = tmp_path / "filtered"
    identities.main(["--repo", str(repo.root), "--genus", "beta", "--accession", C, "--accession", A,
                     "--out", str(out)])
    with (out / "pairs.tsv").open() as stream:
        result, = csv.DictReader(stream, delimiter="\t")
    assert (result["accession_a"], result["accession_b"]) == (A, C)
    assert result["identity_pct"] == f"{100 * int(result['matches']) / int(result['denominator']):.6f}"
    assert (out / "index.html").is_file()
    identities.main(["--repo", str(repo.root), "--genus", "beta", "--accession", A, "--accession", D])
    assert "Identity is unavailable" in capsys.readouterr().out


def test_changed_sequence_only_invalidates_incident_pairs_and_method_invalidates_all(repo, tmp_path, monkeypatch):
    example(repo)
    fill.fill(repo.root, G, "", "all", 10, tmp_path / "base")
    example(repo, relabel=True)
    same = fill.fill(repo.root, G, "", "all", 10, tmp_path / "relabel")
    assert same["reused"] == 4 and same["computed"] == 0
    assert any(r[4].endswith("homin3") for r in read(repo))
    example(repo, changed=True)
    with pytest.raises(SystemExit):
        identities.main(["--repo", str(repo.root), "--genus", "beta"])
    changed = fill.fill(repo.root, G, "", "all", 10, tmp_path / "changed")
    assert changed["computed"] == 2 and changed["reused"] == 2
    monkeypatch.setitem(align.METHOD, "revision", "new-test-revision")
    new = fill.fill(repo.root, G, "", "all", 10, tmp_path / "method")
    assert new["computed"] == 4 and new["reused"] == new["local_cache_hits"] == 0


def test_portable_reuse_preserves_manual_measurements_after_real_refresh(repo, tmp_path, monkeypatch):
    if not all(shutil.which(tool) for tool in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT unavailable")
    published = repo.fasta / (G + "_2025.3.fasta")
    header, _ = read_fasta(published)[0]
    first = header.split(",")[0]
    folder = repo.src / ("db_" + G + "-A") / (G + "-hominid1")
    write_fasta(published, [(header, sequence(162)), (header.replace(first, A), sequence(36))])
    for key, n in ((first, 162), (A, 36), (B, 0)):
        write_fasta(folder / (key + ".fasta"), [(key, sequence(n))])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)

    def refresh(name):
        result = candidate_cycle(repo, ["beta"], tmp_path / name, version="2026.2", refresh_only=True)
        assert result["status"] == "ready", result
        return json.loads((Path(result["exports"][0]["export"]) / "identities/summary.json").read_bytes())

    assert refresh("first")["pair_count"] == 2
    assert fill.fill(repo.root, G, "A", "representatives", 20, tmp_path / "manual")["pair_count"] == 3
    shutil.rmtree(repo.root / "work")
    from scanellome_db.screening.identity import IdentityMatrix
    monkeypatch.setattr(IdentityMatrix, "compare", lambda *_: pytest.fail("Expected persisted comparisons"))
    repeated = refresh("second")
    assert repeated["member_archive_hits"] == repeated["member_comparisons"] == 2
    assert repeated["pair_count"] == 3


def test_damage_is_reported_without_replacement(repo, tmp_path):
    example(repo)
    fill.fill(repo.root, G, "G", "all", 2, tmp_path / "a")
    page = repo.root / "identities" / G / "pairs-00000.tsv"
    page.write_bytes(page.read_bytes() + b"altered")
    with pytest.raises(ValueError, match="checksum mismatch"):
        fill.fill(repo.root, G, "G", "all", 2, tmp_path / "b")
    assert page.read_bytes().endswith(b"altered") and not (tmp_path / "b").exists()


def test_writer_rejects_loss_even_with_replaced_index_hash(repo, tmp_path):
    example(repo)
    fill.fill(repo.root, G, "", "all", 20, tmp_path / "a")
    git(repo.root, "init", "-q", "-b", "dev")
    git(repo.root, "add", "candidates", "identities")
    git(repo.root, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "base")
    base = git(repo.root, "rev-parse", "HEAD").decode().strip()
    prefix = "identities/" + G + "/"
    page, index = (repo.root / prefix / f for f in ("pairs-00000.tsv", "index.json"))
    page.unlink()
    data = json.loads(index.read_bytes())
    index.write_text(json.dumps(dict(data, pages={}, pair_count=0)))
    with pytest.raises(ValueError, match="Lost or changed"):
        store.verify_delta(repo.root, base, [prefix + page.name, prefix + index.name], repo.root)


def test_alpha_mapping_and_named_only():
    table = {"X": ("sha", 120, "3a", "a", "member", "verified"),
             "Y": ("sha", 120, "n/a", "s", "member", "verified")}
    for key in ("D", "3a", ""):
        assert fill.selection(GENERA["alpha"], key, "all", table) == {"3a": ["X"]}
    with pytest.raises(ValueError):
        fill.selection(GENERA["alpha"], "NA", "all", table)
