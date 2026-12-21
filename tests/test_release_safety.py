"""A release must be usable by the same tools that assemble the global FASTA."""

import json
import subprocess

import pytest

from scanellome_db import releases
from scanellome_db.candidate_state import SCHEMA
from scanellome_db.config import GENERA
from scanellome_db.core import digest
from scanellome_db.publication import Publisher, read_fasta


GENUS = GENERA["beta"]


def _fixture(repo, tmp_path, version):
    original = repo.fasta / f"{GENUS}_2025.3.fasta"
    export = tmp_path / f"{GENUS}_{version}.fasta"
    export.write_bytes(original.read_bytes().replace(b"Homo_sapiens", b"Pan_troglodytes"))
    snapshot = repo.root / "candidates" / GENUS
    snapshot.mkdir(parents=True)
    (snapshot / "state.json").write_text(json.dumps(dict(
        schema=SCHEMA, genus=GENUS, target_version=version,
        representatives_sha256=digest(export),
    )))
    return original, export


def test_global_reports_omitted_draft_without_promoting_it(repo, tmp_path, capsys):
    original, export = _fixture(repo, tmp_path, "2026.1")
    out = tmp_path / "default"
    target = releases.assemble_global(repo, out, release="2026.1", genera=[GENUS])
    assert target.read_bytes() == original.read_bytes()
    warning, = json.loads((out / "run.json").read_text())["warnings"]
    assert f"{GENUS} 2025.3" in warning and "2026.1 candidate" in warning
    assert warning in capsys.readouterr().err
    assert warning in (out / "summary.tsv").read_text()

    out = tmp_path / "selected"
    target = releases.assemble_global(
        repo, out, release="2026.1", genera=[GENUS], inputs={GENUS: export}
    )
    assert target.read_bytes() == export.read_bytes()
    assert not json.loads((out / "run.json").read_text())["warnings"]
    assert not capsys.readouterr().err


def test_next_cycle_does_not_warn_for_current_release(repo, tmp_path, capsys):
    _fixture(repo, tmp_path, "2026.2")
    releases.assemble_global(repo, tmp_path / "global", release="2026.1", genera=[GENUS])
    assert not capsys.readouterr().err


def test_changed_during_read_never_writes_an_inconsistent_global(repo, tmp_path, monkeypatch):
    read = releases.annotated_records

    def changed(path, **kwargs):
        records = read(path, **kwargs)
        path.write_bytes(path.read_bytes().replace(b"Homo_sapiens", b"Pan_troglodytes"))
        return records

    monkeypatch.setattr(releases, "annotated_records", changed)
    out = tmp_path / "global"
    with pytest.raises(ValueError, match="changed during assembly"):
        releases.assemble_global(repo, out, release="2026.1", genera=[GENUS])
    assert not out.exists()


def test_prerelease_refuses_headers_that_break_global_assembly(repo):
    record = (repo.fasta / f"{GENUS}_2025.3.fasta").read_bytes()
    versioned = record.replace(b",GENUS=", b".2,GENUS=")
    with pytest.raises(ValueError, match="Duplicate accession"):
        read_fasta(record + versioned, GENUS)
    reordered = record.replace(b"HOST=Homo_sapiens,ICTV=True", b"ICTV=True,HOST=Homo_sapiens")
    with pytest.raises(ValueError, match="SCANellome fields"):
        read_fasta(reordered, GENUS)
    assert read_fasta(reordered, GENUS, strict=False)


@pytest.mark.parametrize("version", ["2026.0", "2026.01"])
def test_prerelease_rejects_noncanonical_versions(repo, monkeypatch, version):
    service = Publisher(repo.root)
    path = f"FASTA/{GENUS}_{version}.fasta"
    monkeypatch.setattr(service, "git", lambda *args: path.encode() if args[0] == "diff" else b"")
    monkeypatch.setattr(service, "blob", lambda *args: (repo.fasta / f"{GENUS}_2025.3.fasta").read_bytes())
    with pytest.raises(ValueError, match="YYYY"):
        service.candidates("a" * 40, "b" * 40)


def test_publication_reads_tags_in_explicit_repo(repo, tmp_path, monkeypatch):
    subprocess.run(["git", "init", "--quiet", str(repo.root)], check=True)
    monkeypatch.chdir(tmp_path)
    assert Publisher(repo.root).tag_commit(f"{GENUS}_2026.1") is None


def test_zero_release_in_existing_tags_and_files(repo):
    service = Publisher(repo.root)
    git = service.git
    git("init", "--quiet")
    old = repo.fasta / f"{GENUS}_2022.0.fasta"
    old.write_bytes((repo.fasta / f"{GENUS}_2025.3.fasta").read_bytes())
    git("add", str(old))
    git(
        "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
        "commit", "-qm", "Historical release",
    )
    git("tag", f"{GENUS}_2022.0")
    item = dict(
        genus=GENUS, version="2026.1", tag=f"{GENUS}_2026.1",
        path=f"FASTA/{GENUS}_2026.1.fasta", records=read_fasta(old.read_bytes(), GENUS),
    )
    service.check_version(item, "HEAD")
    assert old.name in service.release_notes(item, "HEAD")
    git("tag", f"{GENUS}_2027.0")
    with pytest.raises(ValueError, match="newer than 2027.0"):
        service.check_version(item, "HEAD")
