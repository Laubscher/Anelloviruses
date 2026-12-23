"""Candidate downloads are a projection, never an approval or publication input."""

import json
from pathlib import Path

import pytest
import yaml

from scanellome_db import candidate_artifacts as artifacts
from scanellome_db.candidate_cycle import _persist_unclassified
from scanellome_db.candidate_state import json_bytes
from scanellome_db.core import records
from scanellome_db.metadata import fields
from scanellome_db.registry import Entry, encode
from scanellome_db.unclassified import (
    DOWNLOAD, INDEX, LISTING, PREFIX, SOURCES, CandidateDownload, attach, export, local_reader,
)
from test_review_panel import held, render


ACC = "XY123456"
SEQ = "ATGCAATAA"


@pytest.fixture
def pending(repo):
    (repo.src / "accessions.tsv").write_bytes(encode({ACC: Entry("review", "no_hit", False, False, "apply")}))
    observations = [dict(accession=ACC, sequence=seq, kind=kind, reasons=["no_hit"],
                         header=header, origin="a"*64) for seq, kind, header in (
                             ("AAA" + SEQ, "download", ACC + ".1"), (SEQ, "orf1", ACC))]
    _persist_unclassified(repo, observations, {ACC + ".1": dict(source_host="Homo sapiens",
                           country="Madagascar", collection_date="2024", isolate="Test & example")})
    return repo


def test_link_file_and_disappearance_after_assignment(pending, tmp_path):
    repo = pending
    path = repo.root / SOURCES
    path.write_text("accession_version\tstudy_label\treported_genus\tdoi\tgenbank_orf1_nt\tpartial\n"
                    f"{ACC}.1\tExample & test\tHetorquevirus\t10.1234/example\t12\t1\n")
    before = repo.history.read_bytes()
    read = local_reader(repo.root)
    files = {INDEX: b"<main><h1>Candidates</h1><table>existing genus counts</table></main>"}
    attach(tmp_path, files, read)
    assert set(files) == {INDEX, LISTING, DOWNLOAD}
    assert b'1 ORF1 sequence ' in files[INDEX] and b'existing genus counts' in files[INDEX]
    assert b'Example &amp; test' in files[LISTING] and b'Test &amp; example' in files[LISTING]
    assert b'partial ORF1' in files[LISTING] and b'10.1234/example' in files[LISTING]
    assert b'Hetorquevirus' not in files[DOWNLOAD] and b'Hetorquevirus' in files[LISTING]
    (header, seq), = records(files[DOWNLOAD].decode())
    assert seq == SEQ and header.split(",")[0] == ACC
    assert fields(header) == dict(GENUS="Unclassified", GROUP="n/a", SPECIES="Unclassified",
                                  GENOTYPE="n/a", HOST="Homo_sapiens", ICTV="False")
    assert repo.history.read_bytes() == before
    copy = dict(files)
    attach(tmp_path, files, read)
    assert files == copy and files[INDEX].count(b'unclassified-candidates') == 1
    path.write_text(path.read_text().replace(ACC + ".1", ACC + ".2"))
    attach(tmp_path, files, read)
    assert b'10.1234/example' not in files[LISTING]
    repo.history.write_bytes(encode({ACC: Entry("integrated", "record_present", True, True, "apply")}))
    attach(tmp_path, files, read)
    assert files[DOWNLOAD] == b""
    assert b'Unclassified.fasta' not in files[INDEX] + files[LISTING]


@pytest.mark.parametrize("change", ["withdrawn", "resolved", "multiple", "quality", "cross", "other_reason", "monitored"])
def test_skip_any_ambiguous_or_closed_case(pending, change):
    repo = pending
    path = repo.root / PREFIX / "review.json"
    review = json.loads(path.read_bytes())
    row = next(r for r in review["records"].values() if r["kinds"] == ["orf1"])
    if change in ("withdrawn", "monitored"):
        review[change] = {ACC: {}}
    elif change == "resolved":
        row["status"] = "validated"
    elif change == "multiple":
        review["records"]["another"] = row.copy()
    elif change == "quality":
        row["reasons"].append("manual_review")
    elif change == "cross":
        other = repo.root / "candidates/Betatorquevirus/review.json"
        other.parent.mkdir()
        other.write_bytes(json_bytes(dict(review, genus="Betatorquevirus")))
    else:
        repo.history.write_bytes(encode({ACC: Entry("review", "manual_review", False, False, "apply")}))
    path.write_bytes(json_bytes(review))
    assert export(local_reader(repo.root)) == ([], b"")


def test_corrupted_review_fails_before_download(pending):
    path = pending.root / PREFIX / "review.json"
    row = next(r for r in json.loads(path.read_bytes())["records"].values() if r["kinds"] == ["orf1"])
    (path.parent / row["sequence_file"]).write_text("changed")
    with pytest.raises(ValueError, match="Invalid review FASTA"):
        export(local_reader(pending.root))


def test_current_snapshot_is_required_for_publication(pending, tmp_path):
    class Service:
        rev = b"1"*40

        def git(self, *args):
            assert args[1] == "origin/dev"
            return self.rev

        def blob(self, ref, name):
            assert ref == self.rev.decode()
            return local_reader(pending.root)(name)

    service = Service()
    download = CandidateDownload(service)
    (tmp_path / "candidates").mkdir()
    (tmp_path / INDEX).write_text("<h1>Candidates</h1>")
    files = download.plan(tmp_path, {})
    assert files[DOWNLOAD].count(b">") == 1
    assert b'unclassified.html' in files[INDEX]
    download.verify()
    service.rev = b"2"*40
    with pytest.raises(ValueError, match="changed before publication"):
        download.verify()


def test_beta_keeps_its_existing_review_and_tree_action():
    page = render([held(ACC, reasons=["no_hit"])], no_hits=[ACC])
    assert '>Unclassified</span>' in page and 'data-codes="no_hit"' in page
    assert f'betatorquevirus-whole.html?no_hit={ACC}' in page


def test_site_refresh_can_run_without_a_named_tree(tmp_path, monkeypatch):
    jobs = yaml.load((Path(__file__).parents[1] / ".github/workflows/candidate-tree-jobs.yml").read_text(),
                     Loader=yaml.BaseLoader)["jobs"]
    job = jobs["publish_unclassified"]
    assert job["needs"] == "prepare" and "unclassified_changed" in job["if"]
    assert job["concurrency"] == jobs["publish"]["concurrency"]
    assert not any("download-artifact" in step.get("uses", "") for step in job["steps"])
    assert "scanellome_db.unclassified --publish-pages" in job["steps"][-1]["run"]
    output = tmp_path / "outputs"
    monkeypatch.setenv("GITHUB_OUTPUT", str(output))
    monkeypatch.setattr(artifacts, "prepare", lambda *a, **kw: dict(
        ready=False, source_sha="a"*40, skip_reason="No genus", producer={
            "persisted": True, "genera": [], "changes": [{"path": PREFIX + "review.json"}]}))
    artifacts.main(["--run-id", "123", "--consumer-sha", "a"*40, "--provenance", str(tmp_path / "prov"),
                    "--out", str(tmp_path / "out")])
    assert "unclassified_changed=true" in output.read_text()
