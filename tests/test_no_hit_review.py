import json
import shutil

import pytest

from scanellome_db.candidate_cycle import _build_genus, candidate_cycle
from scanellome_db.candidate_state import load_candidate, review_key
from scanellome_db.core import read_fasta, read_ictv
from scanellome_db.no_hit import review_sequences
from scanellome_db.registry import Entry, encode, migrate_bytes, parse, refresh_json

GENUS = "Alphatorquevirus"
TARGET = "A/Alphatorquevirus-homin2/Homo_sapiens"
ACC = "XY123456"
QUERY = "ATG" + "GTC" * 598 + "TAA"
KEY = review_key(ACC, QUERY)


@pytest.fixture
def no_hit_repo(repo, tmp_path):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    # Use the real Alpha prefix in this test database.
    source = repo.src / f"db_{GENUS}-A"
    (source / f"{GENUS}-hominid1").rename(source / f"{GENUS}-homin1")
    for file in (repo.src / "lookUpTable/ICTV.csv", repo.fasta / f"{GENUS}_2025.3.fasta"):
        file.write_text(file.read_text().replace(GENUS + "-hominid1", GENUS + "-homin1")
                        .replace(GENUS + "_hominid1", GENUS + "_homin1"))
    entries = parse(migrate_bytes(repo.root))
    entries[ACC] = Entry("review", "no_hit", False, False, "apply")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    refresh_json(repo.src)
    observations = [
        dict(accession=ACC, sequence=seq, reasons=["no_hit"], kind=kind, origin="a" * 64, header=ACC)
        for kind, seq in [("download", "AAA" + QUERY + "AAA"), ("orf1", QUERY)]
    ]
    _build_genus(repo, GENUS, tmp_path / "baseline", requested_version="2026.1", threads=1,
                 observations=observations)
    assert review_sequences(GENUS, load_candidate(repo, GENUS), []) == {ACC: QUERY}
    return repo


def review(repo, output, action, species="", **kwargs):
    request = dict(actor="curator", review_id=KEY, species=species, action=action,
                   expected_state_sha256=load_candidate(repo, GENUS)["state_sha256"])
    request.update(kwargs)
    return candidate_cycle(repo, [GENUS], output, refresh_only=True, resolution=request)


def test_exclude_closes_both_records(no_hit_repo, tmp_path):
    repo = no_hit_repo
    before = load_candidate(repo, GENUS)["files"]
    cycle = review(repo, tmp_path / "excluded", "exclude")
    assert cycle["status"] == "ready"
    assert parse(repo.history.read_bytes())[ACC] == Entry("excluded", "manual_exclusion", False, False, "candidate_review")
    bundle = load_candidate(repo, GENUS)
    assert review_sequences(GENUS, bundle, []) == {}
    files = bundle["files"]
    assert files["representatives.fasta"] == before["representatives.fasta"]
    assert files["all_sequences.fasta"] == before["all_sequences.fasta"]
    rows = json.loads(files["review.json"])["records"]
    assert len(rows) == 2
    assert all(row["status"] == "rejected" and row["resolution"]["review_id"] == KEY for row in rows.values())


@pytest.mark.parametrize("host,suffix", [("Homo_sapiens", ""), ("Pan_troglodytes", ".Pt")])
def test_assign_new_species(no_hit_repo, tmp_path, host, suffix):
    repo = no_hit_repo
    ictv = repo.src / "lookUpTable/ICTV.csv"
    old = ictv.read_bytes().rstrip(b"\n")
    ictv.write_bytes(old)
    prior = {p: p.read_bytes() for p in repo.fasta.glob("*.fasta")}
    target = TARGET.replace("Homo_sapiens", host)
    cycle = review(repo, tmp_path / "release", "release", target)
    assert cycle["status"] == "ready"
    assert parse(repo.history.read_bytes())[ACC] == Entry("integrated", "manual_release", True, True, "candidate_review")
    assert ictv.read_bytes() == old + b"\nAlphatorquevirus-homin2,FALSE\n"
    assert read_ictv(repo.src)["Alphatorquevirus-homin2"] is False
    source = repo.src / f"db_{GENUS}-A/{GENUS}-homin2/{ACC}{suffix}.fasta"
    assert read_fasta(source) == [(ACC, QUERY)]
    assert all(p.read_bytes() == data for p, data in prior.items())
    bundle = load_candidate(repo, GENUS)
    assert review_sequences(GENUS, bundle, []) == {}
    files = bundle["files"]
    header = f">{ACC},GENUS={GENUS},GROUP=1,SPECIES={GENUS}_homin2,GENOTYPE=n/a,HOST={host},ICTV=False"
    for name in ["all_sequences.fasta", "representatives.fasta"]:
        assert header in files[name].decode().splitlines()
    rows = json.loads(files["review.json"])["records"]
    assert len(rows) == 2
    assert all(row["status"] == "validated" and row["resolution"]["species"] == target for row in rows.values())
    assert not candidate_cycle(repo, [GENUS], tmp_path / "refresh", refresh_only=True)["changed_files"]
    with pytest.raises(ValueError):
        review(repo, tmp_path / "repeat", "exclude")


def source_snapshot(repo):
    return {p.relative_to(repo.root).as_posix(): p.read_bytes()
            for root in [repo.src, repo.fasta, repo.root / "candidates"]
            for p in root.rglob("*") if p.is_file()}


def test_conflict_and_stale_checks_make_no_changes(no_hit_repo, tmp_path):
    repo = no_hit_repo
    ictv = repo.src / "lookUpTable/ICTV.csv"
    with ictv.open("a") as stream:
        stream.write("Alphatorquevirus-Homin4,FALSE\nAlphatorquevirus-homin5%6,True\n")
    root = repo.src / f"db_{GENUS}-B"
    (root / f"{GENUS}-Homin3").mkdir(parents=True)
    bundle = load_candidate(repo, GENUS)
    other, = set(json.loads(bundle["files"]["review.json"])["records"]) - {KEY}
    before = source_snapshot(repo)
    invalid = [
        dict(action="release", species=TARGET, review_id=other),
        dict(action="release", species=TARGET, expected_state_sha256="0" * 64),
        dict(action="release", species=TARGET, actor=""),
        dict(action="release", species=TARGET, expected_state_sha256=None),
        dict(action="exclude", species=TARGET),
        dict(action="rescreen"),
        dict(action="release", species=TARGET.replace("A/", "C/")),
        dict(action="release", species=TARGET.replace("Homo_sapiens", "Unknown")),
        dict(action="release", species=TARGET.replace(GENUS, "Betatorquevirus")),
        dict(action="release", species=TARGET + "/../../etc"),
        dict(action="release", species=TARGET.replace("homin2", "../outside")),
        *[dict(action="release", species=TARGET.replace("2", str(i))) for i in [1, 3, 4, 5, 6]],
    ]
    for idx, request in enumerate(invalid):
        with pytest.raises(ValueError):
            review(repo, tmp_path / f"invalid-{idx}", **request)
    assert source_snapshot(repo) == before
    assert not (repo.src / f"db_{GENUS}-A/{GENUS}-homin2").exists()


@pytest.mark.parametrize("action,species", [("release", TARGET), ("exclude", "")])
def test_failed_verification_rolls_back(no_hit_repo, tmp_path, monkeypatch, action, species):
    repo = no_hit_repo
    before = source_snapshot(repo)

    def fail(*args):
        raise ValueError("Rejected during verification")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="Rejected during verification"):
        review(repo, tmp_path / "failed", action, species)
    assert source_snapshot(repo) == before
    assert not (repo.src / f"db_{GENUS}-A/{GENUS}-homin2").exists()


def test_stale_registry_and_quality_reject_release(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    before = source_snapshot(repo)
    monkeypatch.setattr("scanellome_db.policy.CurationPolicy.quality", lambda *a: ["possible_internal_stop"])
    with pytest.raises(ValueError, match="quality"):
        review(repo, tmp_path / "bad", "release", TARGET)
    assert source_snapshot(repo) == before
    entries = parse(repo.history.read_bytes())
    entries[ACC] = Entry("excluded", "manual_exclusion", False, False, "candidate_review")
    repo.history.write_bytes(encode(entries))
    refresh_json(repo.src)
    before = source_snapshot(repo)
    with pytest.raises(ValueError, match="no longer held"):
        review(repo, tmp_path / "changed", "exclude")
    assert source_snapshot(repo) == before


def test_unassigned_group_is_explicit(no_hit_repo, tmp_path):
    repo = no_hit_repo
    (repo.src / f"db_{GENUS}-NA").mkdir()
    cycle = review(repo, tmp_path / "release-na", "release", TARGET.replace("A/", "NA/"))
    assert cycle["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    assert f">{ACC},GENUS={GENUS},GROUP=n/a,SPECIES={GENUS}_homin2" in bundle["files"]["all_sequences.fasta"].decode()


def test_new_species_cannot_write_through_lookup_link(no_hit_repo, tmp_path):
    repo = no_hit_repo
    path = repo.src / "lookUpTable/ICTV.csv"
    target = tmp_path / "protected.csv"
    path.rename(target)
    path.symlink_to(target)
    before = target.read_bytes()
    with pytest.raises(ValueError, match="Symlinked"):
        review(repo, tmp_path / "bad", "release", TARGET)
    assert target.read_bytes() == before
    assert parse(repo.history.read_bytes())[ACC].status == "review"


def test_provisional_taxonomy_survives_refresh_without_becoming_a_reference(no_hit_repo, tmp_path):
    from scanellome_db.candidate_pages import render_review
    from scanellome_db.classify import References
    from scanellome_db.publication import read_fasta as release_fasta

    repo = no_hit_repo
    with pytest.raises(ValueError, match="out of sequence"):
        review(repo, tmp_path / "skipped", "release", "A/Unclassified-TTV-002A/Homo_sapiens")
    label = "Unclassified-TTV-001A"
    target = f"A/{label}/Homo_sapiens"
    before = load_candidate(repo, GENUS)
    old = release_fasta(before["files"]["representatives.fasta"], GENUS)
    result = review(repo, tmp_path / "provisional", "release", target)
    assert result["status"] == "ready"
    assert parse(repo.history.read_bytes())[ACC] == Entry(
        "integrated", "pending_taxonomy", True, True, "candidate_review")
    assert read_ictv(repo.src)[label] is False
    refs = References(repo.src, [GENUS])
    assert not any(a == ACC for root in refs.by_root.values() for _, a, _ in root)
    assert not candidate_cycle(repo, [GENUS], tmp_path / "again", refresh_only=True)["changed_files"]
    current = load_candidate(repo, GENUS)
    for name in ("representatives.fasta", "all_sequences.fasta"):
        released = release_fasta(current["files"][name], GENUS)
        seq, tags = released.pop(ACC)
        assert seq == QUERY and tags["SPECIES"] == label and tags["ICTV"] == "False"
        assert released == old
    rows = json.loads(current["files"]["review.json"])["records"]
    assert len(rows) == 2 and all(r["reasons"] == ["no_hit"] and r["status"] == "validated"
                                  and r["resolution"]["species"] == target for r in rows.values())
    page = render_review(GENUS, current)
    assert "Species pending manual classification" in page
    assert f'data-species="{label}"' in page


def test_unclassified_names_are_explicit_and_reserved():
    from scanellome_db.candidate_actions import allowed_path
    from scanellome_db.no_hit_review import split_target
    from scanellome_db.species_numbering import verify_number

    genus = "Betatorquevirus"
    label = "Unclassified-TTMV-018F"
    path = f"src/db_{genus}-F/{label}/XY123456.fasta"
    assert not allowed_path(path)
    assert allowed_path(path, adding_species=True)
    assert split_target(genus, f"F/{label}/Homo_sapiens") == ("F", label, "Homo_sapiens")
    verify_number(genus, "F", label, ["Unclassified-TTMV-047K"])
    with pytest.raises(ValueError, match="reserved"):
        verify_number(genus, "F", label, [label.lower()])
    for bad in ("TTMV-018A", "TTMDV-018F", "TTMV-000F", "TTMV-18F", "TTMV-018F."):
        bad_label = "Unclassified-" + bad
        with pytest.raises(ValueError):
            split_target(genus, f"F/{bad_label}/Homo_sapiens")
        assert not allowed_path(path.replace(label, bad_label), adding_species=True)
