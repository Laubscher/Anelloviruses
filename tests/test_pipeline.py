import csv
from pathlib import Path
from fractions import Fraction
from unittest.mock import patch
import pytest
from scanellome_db.acquisition import collect, import_fasta, load_snapshot
from scanellome_db.application import apply_run
from scanellome_db.config import GENERA, source_fingerprint
from scanellome_db.core import write_fasta
from scanellome_db.pipeline import review
from scanellome_db.policy import CurationPolicy


def input_run(repo, tmp_path):
    seq = "ATG" + "CAA" * 598 + "TAA"
    source = tmp_path / "input.fa"
    write_fasta(
        source,
        [
            ("NZ123456", seq),
            ("NZ123457", seq),
            ("NZ123458", "ATG" + "TAR" + "CAA" * 597 + "TAA"),
        ],
    )
    snapshot = tmp_path / "input"
    import_fasta(repo, "he", source, snapshot, orf1=True, host="Homo_sapiens")
    run = tmp_path / "review"
    review(repo, snapshot, run, threads=2)
    return run


def test_complete_api_preparation_application_and_idempotence(repo, tmp_path):
    before = source_fingerprint(repo.src)
    run = input_run(repo, tmp_path)
    assert source_fingerprint(repo.src) == before
    decisions = list(
        csv.DictReader((run / "reports/decisions.tsv").open(), delimiter="\t")
    )
    assert {r["accession"] for r in decisions if r["status"] == "candidate"} == {
        "NZ123456",
        "NZ123457",
    }
    assert (
        next(r for r in decisions if r["accession"] == "NZ123458")["status"] == "review"
    )
    result = apply_run(repo, run)
    assert result["applied_sequences"] == 2
    assert "NZ123458" not in (repo.src / "acc.csv").read_text()
    after = source_fingerprint(repo.src)
    assert apply_run(repo, run)["status"] == "applied"
    assert source_fingerprint(repo.src) == after


def test_interrupted_apply_resumes_without_reclassification(repo, tmp_path):
    import scanellome_db.application as app

    run = input_run(repo, tmp_path)
    original = app.publish_file
    calls = []

    def interrupted(*args):
        calls.append(args)
        if len(calls) == 2:
            raise OSError("simulated interruption")
        return original(*args)

    with patch.object(app, "publish_file", interrupted), pytest.raises(OSError):
        apply_run(repo, run)
    with patch(
        "scanellome_db.pipeline.review", side_effect=AssertionError("must not classify")
    ):
        assert apply_run(repo, run)["applied_sequences"] == 2
    assert (repo.src / "acc.csv").read_text().count("NZ123456\n") == 1


def test_tampered_prepared_sequence_is_rejected(repo, tmp_path):
    run = input_run(repo, tmp_path)
    path = next((run / "staging/src").rglob("*.fasta"))
    path.write_text(path.read_text().replace("CAA", "GAA", 1))
    with pytest.raises(ValueError, match="changed"):
        apply_run(repo, run)


def test_metadata_change_blocks_apply(repo, tmp_path):
    run = input_run(repo, tmp_path)
    (repo.root / "config/curation.tsv").write_text(
        "accession\tstatus\treason\nNZ123456\tdeferred\treview\n"
    )
    with pytest.raises(ValueError, match="curation"):
        apply_run(repo, run)


def test_acquisition_filters_patent_and_curated_accessions(repo, tmp_path):
    (repo.root / "config/curation.tsv").write_text(
        "accession\tstatus\treason\nNZ123457\tdeferred\tmanual_review\n"
    )

    class Client:
        def search(self, genus, term):
            ids = (
                ["NZ123456.1"]
                if "gbdiv_pat" in term
                else []
                if "gbdiv_syn" in term
                else ["NZ123456.1", "NZ123457.1"]
            )
            return ids, {"query": term, "query_translation": term, "count": len(ids)}

        def request(self, *args, **kwargs):
            raise AssertionError("Excluded records must not be downloaded")

    info = collect(repo, ["he"], tmp_path / "input", client=Client())
    assert info["files"][GENERA["he"]]["count"] == 0
    _, work, ledger = load_snapshot(
        repo, tmp_path / "input", CurationPolicy.load(repo.curation)
    )
    assert not work[GENERA["he"]]
    assert {r[2] for r in ledger} == {"excluded", "deferred"}


def test_multi_species_candidate_is_never_a_reference(repo, tmp_path):
    from scanellome_db.classify import References

    genus = GENERA["he"]
    seq = "ATG" + "CAA" * 598 + "TAA"
    folder = repo.src / ("db_" + genus + "-NA") / (genus + "-hominid2")
    folder.mkdir()
    write_fasta(folder / "NZ888888.fasta", [("NZ888888", seq)])
    with (repo.src / "lookUpTable/ICTV.csv").open("a") as fp:
        fp.write(genus + "-hominid2,True\n")
    with patch.object(
        References, "add", side_effect=AssertionError("ambiguous reference added")
    ):
        run = input_run(repo, tmp_path)
    assert not list((run / "staging/src").rglob("*.fasta"))
    assert (
        "best_ictv_identity_review"
        not in (run / "reports/classification.tsv").read_text()
    )  # exact tie
    assert "tied_ictv_identity" in (run / "reports/classification.tsv").read_text()


def test_nonhuman_host_survives_staging_apply_and_export(repo, tmp_path):
    from scanellome_db.metadata import database_records, prior

    genus = GENERA["he"]
    source = tmp_path / "nonhuman.fa"
    write_fasta(source, [("NZ123456", "ATG" + "CAA" * 598 + "TAA")])
    import_fasta(
        repo, "he", source, tmp_path / "input", orf1=True, host="Pan_troglodytes"
    )
    review(repo, tmp_path / "input", tmp_path / "review", threads=1)
    apply_run(repo, tmp_path / "review")
    path = (
        repo.src / ("db_" + genus + "-NA") / (genus + "-hominid1") / "NZ123456.Pt.fasta"
    )
    assert path.is_file()
    records, _ = database_records(repo, genus, prior(repo, genus)[1])
    assert ",HOST=Pan_troglodytes," in records["NZ123456"][0]


def test_references_only_in_group_are_not_added_to_history(repo, tmp_path):
    folder = repo.src / "db_Group-Alpha/Alpha-A"
    write_fasta(folder / "NZ999999.fasta", [("NZ999999", "ATG" + "CAA" * 598 + "TAA")])
    run = input_run(repo, tmp_path)
    apply_run(repo, run)
    assert "NZ999999" not in (repo.src / "acc.csv").read_text()


def test_missing_ictv_on_other_genus_does_not_block_classification(repo, tmp_path):
    path = repo.fasta / (GENERA["lamed"] + "_2025.3.fasta")
    path.write_text(path.read_text().replace(",ICTV=True", ""))
    run = input_run(repo, tmp_path)
    assert len(list((run / "staging/src").rglob("*.fasta"))) == 2
