from hashlib import sha256

import pytest

from scanellome_db.candidate_actions import git
from scanellome_db.visualization.tip_history import published_accessions


GENUS = "Alphatorquevirus"
RELEASE = "FASTA/" + GENUS + "_2026.10.fasta"


def write(repo, name, text="placeholder"):
    path = repo / name
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(text)
    return path


def commit(repo):
    git(repo, "add", ".")
    git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.org", "commit", "-m", "fixture")
    return git(repo, "rev-parse", "HEAD").decode().strip()


@pytest.fixture
def history(tmp_path):
    git(tmp_path, "init", "-q")
    write(tmp_path, "FASTA/" + GENUS + "_2026.9.fasta", ">XY100004\n")
    release = write(tmp_path, RELEASE, ">XY100001.2,HOST=One\n")
    descriptor = dict(published_fasta_sha256=sha256(release.read_bytes()).hexdigest(),
                      published_representatives=["XY100001"])
    old = write(tmp_path, "src/db_Alphatorquevirus-A/example/XY100002.fasta")
    write(tmp_path, "src/db_AlphatorquevirusExtra/example/XY100003.fasta")
    commit(tmp_path)
    old.unlink()
    write(tmp_path, "src/db_Alphatorquevirus-B/example/XY100002.Other.fasta")
    write(tmp_path, "src/db_Alphatorquevirus-B/example/XY100003.fasta")
    return descriptor, commit(tmp_path)


def test_new_nonrepresentative_and_host_rename(tmp_path, history):
    descriptor, ref = history
    old = published_accessions(tmp_path, GENUS, descriptor, ref)
    assert old == {"XY100001", "XY100002"}
    assert {"XY100002", "XY100003"} - old == {"XY100003"}


def test_metadata_edit_does_not_reset_release_date(tmp_path, history):
    descriptor, _ = history
    release = write(tmp_path, RELEASE, ">XY100001.2,HOST=Two\n")
    descriptor["published_fasta_sha256"] = sha256(release.read_bytes()).hexdigest()
    assert published_accessions(tmp_path, GENUS, descriptor, commit(tmp_path)) == {"XY100001", "XY100002"}


def test_missing_or_mismatched_history(tmp_path, history):
    descriptor, ref = history
    for missing in (None, "", "HEAD", "f" * 40):
        assert published_accessions(tmp_path, GENUS, descriptor, missing) is None
    assert published_accessions(tmp_path, GENUS, dict(descriptor, published_fasta_sha256="1" * 64), ref) is None
    assert published_accessions(tmp_path, GENUS, dict(descriptor, published_representatives=[]), ref) is None
    empty = tmp_path / "empty"
    empty.mkdir()
    git(empty, "init", "-q")
    assert published_accessions(empty, GENUS, descriptor, ref) is None
    write(empty, RELEASE, ">XY100001.2,HOST=One\n")
    assert published_accessions(empty, GENUS, descriptor, commit(empty)) is None


def test_shallow_history_is_not_a_baseline(tmp_path, history):
    descriptor, ref = history
    write(tmp_path, ".git/shallow", ref + "\n")
    assert published_accessions(tmp_path, GENUS, descriptor, ref) is None


def test_fresh_accessions_are_relative_to_the_release_even_in_a_cached_view():
    from scanellome_db.visualization.tip_history import mark_new_accessions
    info = {"lifecycle": "candidate"}
    record = {"proposed_metadata": {"XY1.2": {}, "XY2": {}, "XY3": {}}, "json": {"meta": {"scanellome": info}}}
    mark_new_accessions(record, {"XY1", "XY2"})
    assert info["new_accessions"] == ["XY3"]
    mark_new_accessions(record, {"XY1", "XY2", "XY3"})
    assert info["new_accessions"] == []
    mark_new_accessions(record, None)
    assert "new_accessions" not in info


def test_beta_historical_filename_is_not_a_new_accession(tmp_path):
    git(tmp_path, "init", "-q")
    genus = "Betatorquevirus"
    release = write(tmp_path, f"FASTA/{genus}_2025.3.fasta", ">XY100001\n")
    write(tmp_path, f"src/db_{genus}-F/{genus}-homini36/Torque_teno_mini_virus_36_XY100002.fasta")
    descriptor = dict(published_fasta_sha256=sha256(release.read_bytes()).hexdigest(),
                      published_representatives=["XY100001"])
    assert published_accessions(tmp_path, genus, descriptor, commit(tmp_path)) == {"XY100001", "XY100002"}
