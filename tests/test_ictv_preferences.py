"""Candidate representative preferences, exclusions and coverage after a swap."""
import json
import shutil

import pytest

from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate
from scanellome_db.core import accession, read_fasta, write_fasta
from scanellome_db.registry import migrate_bytes


GENUS = "Hetorquevirus"
EXEMPLAR = "XY123456"
OTHER = "XY123457"


def refresh(repo, out):
    result = candidate_cycle(repo, [GENUS], out, refresh_only=True)
    assert result["status"] == "ready", result
    return load_candidate(repo, GENUS)


def policy(repo, action, replaces=""):
    (repo.root / "config/ictv_exemplars.tsv").write_text(
        "genus\tictv_species\taccession\taction\treplaces\treason\n"
        f"{GENUS}\t{GENUS} hominid1\t{EXEMPLAR}\t{action}\t{replaces}\ttest\n"
    )


@pytest.fixture
def pair(repo):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    header, sequence = read_fasta(published)[0]
    old = accession(header)
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    # Both are covered by the published representative, but not by each other.
    for key, offset, block in ((EXEMPLAR, 603, "T"), (OTHER, 1083, "G")):
        variant = sequence[:offset] + block * 120 + sequence[offset + 120:]
        write_fasta(folder / f"{key}.fasta", [(key, variant)])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    return old, published


@pytest.fixture
def cluster(repo, tmp_path, pair):
    old, published = pair
    before = refresh(repo, tmp_path / "before")
    members = json.loads(before["files"]["members.json"])
    assert {members[k]["representative"] for k in (old, EXEMPLAR, OTHER)} == {old}
    return old, published, before


def test_preferred_exemplar_replaces_and_uncovered_member_is_reselected(repo, tmp_path, cluster):
    old, published, before = cluster
    released = published.read_bytes()
    policy(repo, "replace", old)
    after = refresh(repo, tmp_path / "replace")
    files = after["files"]
    members = json.loads(files["members.json"])
    snapshot = json.loads(files["tree_snapshot.json"])
    assert set(snapshot["representatives"]) == {EXEMPLAR, OTHER}
    assert snapshot["published_representatives"] == [old]
    assert published.read_bytes() == released
    assert files["all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    assert members[old]["status"] == "eligible"
    assert members[old]["representative"] == EXEMPLAR
    assert all(members[key]["representative"] == key for key in (EXEMPLAR, OTHER))
    repeated = refresh(repo, tmp_path / "repeat")
    assert repeated["state_sha256"] == after["state_sha256"]


def test_swap_does_not_authorize_a_different_published_record(repo, tmp_path, cluster):
    old, published, _ = cluster
    policy(repo, "replace", old)
    after = refresh(repo, tmp_path / "replace")
    assert old not in json.loads(after["files"]["tree_snapshot.json"])["representatives"]
    header, sequence = read_fasta(published)[0]
    write_fasta(published, [(header, sequence[:3] + "CAG" + sequence[6:])])
    result = candidate_cycle(repo, [GENUS], tmp_path / "changed", refresh_only=True)
    assert result["status"] == "incomplete"
    assert old in result["exports"][0]["error"]
    assert load_candidate(repo, GENUS)["state_sha256"] == after["state_sha256"]


def test_exception_leaves_protected_cluster_unchanged(repo, tmp_path, cluster):
    _, _, before = cluster
    policy(repo, "exception")
    after = refresh(repo, tmp_path / "except")
    assert after["state_sha256"] == before["state_sha256"]


def test_preference_cannot_override_registry_exclusion(repo, tmp_path, cluster):
    old, _, _ = cluster
    (repo.root / "config/curation.tsv").write_text(
        "accession\tstatus\treason\n" + EXEMPLAR + "\texcluded\tinvalid_orf\n"
    )
    repo.history.write_bytes(migrate_bytes(repo.root))
    policy(repo, "replace", old)
    after = refresh(repo, tmp_path / "excluded")
    files = after["files"]
    assert json.loads(files["members.json"])[EXEMPLAR]["status"] == "excluded"
    assert json.loads(files["tree_snapshot.json"])["representatives"] == [old]
    assert EXEMPLAR.encode() not in files["all_sequences.fasta"]


def test_prefer_without_replacement_keeps_both_representatives(repo, tmp_path, cluster):
    old, _, _ = cluster
    policy(repo, "prefer")
    after = refresh(repo, tmp_path / "prefer")
    files = after["files"]
    assert set(json.loads(files["tree_snapshot.json"])["representatives"]) == {old, EXEMPLAR}
    assert json.loads(files["members.json"])[OTHER]["representative"] == old


def test_replacement_before_first_candidate_records_published_baseline(repo, tmp_path, pair):
    old, _ = pair
    policy(repo, "replace", old)
    first = refresh(repo, tmp_path / "first")
    snapshot = json.loads(first["files"]["tree_snapshot.json"])
    assert set(snapshot["representatives"]) == {EXEMPLAR, OTHER}
    assert refresh(repo, tmp_path / "second")["state_sha256"] == first["state_sha256"]


def test_displaced_genotype_stays_with_its_original_accession(repo, tmp_path, pair):
    old, published = pair
    header, seq = read_fasta(published)[0]
    write_fasta(published, [(header.replace("GENOTYPE=n/a", "GENOTYPE=F7"), seq)])
    policy(repo, "replace", old)
    first = refresh(repo, tmp_path / "promote")
    second = refresh(repo, tmp_path / "again")
    assert first["state_sha256"] == second["state_sha256"]
    all_headers = {accession(line[1:]): line for line in second["files"]["all_sequences.fasta"].decode().splitlines() if line.startswith(">")}
    assert "GENOTYPE=F7," in all_headers[old]
    assert "GENOTYPE=n/a," in all_headers[EXEMPLAR]


def test_global_threshold_rechecks_cd_hit_links_only_for_displaced_members():
    from scanellome_db.representatives import _verify_reassigned

    def row(key, base):
        return (key + ",GENUS=Hetorquevirus,GROUP=n/a,SPECIES=Hetorquevirus_hominid1,"
                "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True", base * 100)

    records = {"A": row("A", "A"), "B": row("B", "A"), "C": row("C", "C")}
    chosen = {}
    rechecked = _verify_reassigned(
        records, {"A", "B"}, chosen, {key: key for key in records},
        {"A": "protected", "B": "protected", "C": "protected"}, {}
    )
    assert rechecked == {"A": "A", "B": "A"}
    assert set(chosen) == {"A"}


def test_duplicate_policy_does_not_alter_members(repo, tmp_path, cluster):
    old, _, before = cluster
    policy(repo, "replace", old)
    path = repo.root / "config/ictv_exemplars.tsv"
    path.write_text(path.read_text() + path.read_text().splitlines(keepends=True)[1])
    result = candidate_cycle(repo, [GENUS], tmp_path / "dup", refresh_only=True)
    assert result["status"] == "incomplete"
    assert "duplicate" in result["exports"][0]["error"]
    assert load_candidate(repo, GENUS)["state_sha256"] == before["state_sha256"]


def test_withdraw_and_restore_former_representative_as_member(repo, tmp_path, cluster):
    old, published, _ = cluster
    released = published.read_bytes()
    policy(repo, "replace", old)
    promoted = refresh(repo, tmp_path / "promote")
    for action in ("withdraw", "restore"):
        result = candidate_cycle(
            repo, [GENUS], tmp_path / action, refresh_only=True,
            resolution=dict(actor="curator", action=action, accessions=[old]),
        )
        assert result["status"] == "ready", result
        state = load_candidate(repo, GENUS)["files"]
        status = json.loads(state["members.json"])[old]["status"]
        assert status == ("excluded" if action == "withdraw" else "eligible")
        assert state["representatives.fasta"] == promoted["files"]["representatives.fasta"]
    again = refresh(repo, tmp_path / "again")
    assert again["files"]["all_sequences.fasta"] == promoted["files"]["all_sequences.fasta"]
    assert published.read_bytes() == released


def test_mh649029_only_accepts_reviewed_terminal_alert():
    from pathlib import Path

    from scanellome_db.core import InvalidORF1, validate_orf1
    from scanellome_db.ictv_representatives import preferences, reviewed_terminal_alert
    from scanellome_db.visualization.protein import translate_public

    root = Path(__file__).resolve().parents[1]
    folder = root / "src/db_Betatorquevirus-E/Betatorquevirus-homini33"
    (key, seq), = read_fasta(folder / "MH649029.fasta")
    assert key == "MH649029" and len(seq) == 1497
    assert len(translate_public(seq, key)[0]) == 498
    with pytest.raises(InvalidORF1):
        validate_orf1(seq, key)
    header = (key + ",GENUS=Betatorquevirus,GROUP=E,SPECIES=Betatorquevirus_homini33,"
              "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True")
    row = {"accession": key, "status": "short_c_terminus"}
    active = preferences(root, "Betatorquevirus")
    assert reviewed_terminal_alert(row, (header, seq), active)
    assert not reviewed_terminal_alert(row, (header, seq), {})
    assert not reviewed_terminal_alert(row, (header, seq), {key: "PV860837"})
    assert not reviewed_terminal_alert(row, (header, seq[:-3] + "TAA"), active)
    assert not reviewed_terminal_alert(row, (header.replace("homini33", "homini3"), seq), active)
    assert not reviewed_terminal_alert(dict(row, accession="PV860837"), (header, seq), active)
    for status in ("short_n_terminus", "possible_frameshift", "invalid_orf"):
        assert not reviewed_terminal_alert(dict(row, status=status), (header, seq), active)
