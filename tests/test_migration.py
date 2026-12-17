import csv
import shutil

import pytest

from scanellome_db.config import GENERA
from scanellome_db.core import read_fasta
from scanellome_db.metadata import annotated_records
from scanellome_db.representatives import build_representatives


def export(repo, output, **kwargs):
    if not all(shutil.which(tool) for tool in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT not installed")
    return build_representatives(
        repo, GENERA["gamma"], output, release="2026.1", **kwargs
    )


def read_rows(path):
    return list(csv.DictReader(path.read_text().splitlines(), delimiter="\t"))


def previous_file(repo):
    return repo.fasta / (GENERA["gamma"] + "_2025.3.fasta")


def test_excluded_historical_record_is_preserved_for_preview_only(repo, tmp_path):
    previous = previous_file(repo)
    before = previous.read_bytes()
    acc = next(iter(annotated_records(previous)))
    (repo.src / "AC_list/blocked.txt").write_text(acc + "\n")
    dest = tmp_path / "out"
    with pytest.raises(ValueError, match=acc):
        export(repo, dest)
    assert not dest.exists()
    report = export(repo, dest, preview=True)
    assert report["exclusion_conflicts"] == 1
    assert report["removed_representatives"] == 0
    assert read_rows(dest / "exclusion_conflicts.tsv")[0]["accession"] == acc
    assert (
        previous.read_bytes()
        == (dest / "representatives.preview.fasta").read_bytes()
        == before
    )
    assert not list(dest.glob("*_2026.1.fasta"))


def test_preview_reports_archived_label_but_does_not_write_ictv(repo, tmp_path):
    table = repo.src / "lookUpTable/ICTV.csv"
    table.write_text(
        "".join(
            line
            for line in table.read_text().splitlines(True)
            if not line.startswith(GENERA["gamma"] + "-")
        )
    )
    before = table.read_bytes()
    dest = tmp_path / "out"
    with pytest.raises(ValueError, match="Missing ICTV"):
        export(repo, dest)
    summary = export(repo, dest, preview=True)
    assert summary["missing_ictv_labels"] == 1
    assert read_rows(dest / "missing_ictv.tsv")[0]["archived_label"] == "True"
    assert table.read_bytes() == before


def test_missing_label_has_no_invented_default(repo, tmp_path):
    (repo.src / "lookUpTable/ICTV.csv").write_text("")
    source = next(repo.src.glob("db_Gammatorquevirus-*/*/*.fasta"))
    source.parent.rename(source.parent.with_name("Gammatorquevirus-hominid2"))
    with pytest.raises(ValueError, match="Missing ICTV"):
        export(repo, tmp_path / "out", preview=True)


def test_modified_source_does_not_overwrite_historical_reference(repo, tmp_path):
    previous = previous_file(repo)
    before = previous.read_bytes()
    src = next(repo.src.glob("db_Gammatorquevirus-*/*/*.fasta"))
    header, seq = read_fasta(src)[0]
    src.write_text(f">{header}\n{seq[:-3]}CCC{seq[-3:]}\n")
    dest = tmp_path / "out"
    report = export(repo, dest)
    assert report["screened_sequences"] == 0
    assert (dest / (GENERA["gamma"] + "_2026.1.fasta")).read_bytes() == before
    assert read_rows(dest / "historical_review.tsv")[0]["issue"] == "changed_record"


def test_exclusion_is_never_added_to_preview(repo, tmp_path):
    previous = previous_file(repo)
    src = next(repo.src.glob("db_Gammatorquevirus-*/*/*.fasta"))
    src.with_name("XY123456.fasta").write_text(">XY123456\n" + "CCC" * 599 + "TGA\n")
    repo.curation.write_text("accession\tstatus\treason\nXY123456\tdeferred\treview\n")
    dest = tmp_path / "out"
    report = export(repo, dest, preview=True, accessions=["XY123456"])
    assert report["screened_sequences"] == 0
    assert report["exclusion_conflicts"] == 1
    assert (
        dest / "representatives.preview.fasta"
    ).read_bytes() == previous.read_bytes()
