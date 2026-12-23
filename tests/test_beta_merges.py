"""The Beta 2026.2 exception must not weaken ordinary representative protection."""
import json
import shutil

import pytest

from scanellome_db.beta_merges import GENUS, PLAN, VERSION, approved_merge, migrate
from scanellome_db.candidate_cycle import _tree_snapshot, candidate_cycle
from scanellome_db.candidate_state import empty_review, install_candidate, load_candidate, sha, snapshot_files
from scanellome_db.core import write_fasta
from scanellome_db.identity_store import _write_index, catalogue, iter_rows, read_index
from scanellome_db.registry import Entry, encode
from scanellome_db.repository import Repository
from scanellome_db.representative_review import fasta_bytes


def setup_beta(tmp_path, monkeypatch, divergent=""):
    root = tmp_path / "repository"
    src = root / "src"
    (src / "lookUpTable").mkdir(parents=True)
    for script in ("ORF1.sh", "codon_terminaison_check.sh"):
        (src / script).touch()
    (root / "config").mkdir()
    (root / "FASTA").mkdir()
    (root / "identities").mkdir()
    (src / "lookUpTable/HOST.csv").write_text("Hs,Homo_sapiens\n")
    table = []
    leaders, all_records, members = {}, {}, {}
    for old, (keep, group, species, clusters) in PLAN.items():
        folder = src / f"db_{GENUS}-{group}" / f"{GENUS}-{species}"
        folder.mkdir(parents=True)
        table.append(f"{GENUS}-{species},True\n")
        for leader, keys in clusters.items():
            for key in keys:
                seq = "ATG" + ("GCT" if key == divergent else "CAA") * 598 + "TAA"
                header = (f"{key},GENUS={GENUS},GROUP={group},SPECIES={GENUS}_{species},"
                          "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True")
                write_fasta(folder / (key + ".fasta"), [(key, seq)])
                all_records[key] = header, seq
                members[key] = dict(status="eligible", representative=leader,
                                    record_sha256=sha((header + "\n" + seq).encode()),
                                    sequence_sha256=sha(seq.encode()))
            leaders[leader] = all_records[leader]
    (src / "lookUpTable/ICTV.csv").write_text("".join(table))
    (src / "accessions.tsv").write_bytes(encode({k: Entry("integrated", "record_present", True, True, "database")
                                                 for k in all_records}))
    monkeypatch.setattr(Repository, "revision", lambda self: "a" * 40)
    repo = Repository(root)
    published = repo.fasta / f"{GENUS}_2026.1.fasta"
    published.write_bytes(fasta_bytes(leaders))
    review = empty_review(GENUS)
    tree, count = _tree_snapshot(all_records, leaders, members, published, review, {})
    counts = dict(representatives=6, eligible_sequences=24, tree_sequences=count, open_review=0)
    data, _ = snapshot_files(repo, GENUS, published.read_bytes(), members, review, {},
                             version=VERSION, counts=counts, tree_files=tree)
    install_candidate(repo, GENUS, data, expected_state_hash=None)
    _write_index(root / "identities" / GENUS, GENUS, data["state.json"], catalogue(GENUS, data),
                 iter([("MN768741", "MN770630", 1800, 1800)]))
    return repo, published


def test_only_approved_representatives_change_and_archive_survives(tmp_path, monkeypatch):
    repo, published = setup_beta(tmp_path, monkeypatch)
    initial = load_candidate(repo, GENUS)
    archive = read_index(repo.root, GENUS)
    assert migrate(repo) == "verified"
    assert initial == load_candidate(repo, GENUS)
    assert migrate(repo, apply=True) == "applied"
    merged = load_candidate(repo, GENUS)
    assert migrate(repo, apply=True) == "already applied"
    assert merged == load_candidate(repo, GENUS)
    before, after = initial["files"], merged["files"]
    assert published.read_bytes() == before["representatives.fasta"]
    assert after["all_sequences.fasta"] == before["all_sequences.fasta"]
    assert (repo.root / "candidates" / f"{GENUS}_{VERSION}.fasta").read_bytes() == after["representatives.fasta"]
    new_index = read_index(repo.root, GENUS)
    assert new_index["pages"] == archive["pages"]
    assert new_index["state_sha256"] == merged["state_sha256"]
    assert len(list(iter_rows(repo.root, GENUS, new_index))) == 1
    old, new = (json.loads(f["members.json"]) for f in (before, after))
    assert {k: new[k]["representative"] for k in new if new[k] != old[k]} == {
        "MN768741": "MN770630", "MN770940": "MN768660", "MN768797": "MN768660", "MN773978": "MN770578"}
    snapshot = json.loads(after["tree_snapshot.json"])
    assert set(snapshot["representatives"]) == {"MN770630", "MN768660", "MN770578"}
    assert len(snapshot["published_representatives"]) == 6
    assert not approved_merge("MN768741", ("mismatch", "ATGTAA"), {}, new, json.loads(after["review.json"]))


def test_uncovered_member_blocks_all_three_merges(tmp_path, monkeypatch):
    repo, _ = setup_beta(tmp_path, monkeypatch, "MN768797")
    saved, index = load_candidate(repo, GENUS), read_index(repo.root, GENUS)
    with pytest.raises(ValueError, match="Insufficient direct ORF1 coverage for MN768797"):
        migrate(repo, apply=True)
    assert saved == load_candidate(repo, GENUS)
    assert index == read_index(repo.root, GENUS)


def test_merge_survives_a_normal_cycle(tmp_path, monkeypatch):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    repo, _ = setup_beta(tmp_path, monkeypatch)
    migrate(repo, apply=True)
    before = load_candidate(repo, GENUS)["files"]
    for run in ("first", "second"):
        result = candidate_cycle(repo, ["beta"], tmp_path / run, refresh_only=True)
        assert result["status"] == "ready", result
        after = load_candidate(repo, GENUS)["files"]
        for name in ("members.json", "representatives.fasta", "tree_snapshot.json"):
            assert before[name] == after[name]
