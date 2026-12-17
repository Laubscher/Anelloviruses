from pathlib import Path
from scanellome_db.orf import extract_orfs, read_batch


def test_original_scripts_give_same_results_serial_and_parallel(repo, tmp_path):
    complete = "ATG" + "CAA" * 598 + "TAA"
    reverse = ("ACG" + "GCC" * 598 + "TAG").translate(str.maketrans("ACGT", "TGCA"))[
        ::-1
    ]
    rows = [("NZ123456", complete), ("NZ123457", reverse), ("NZ123458", "C" * 1900)]
    serial = tmp_path / "serial"
    parallel = tmp_path / "parallel"
    serial.mkdir()
    parallel.mkdir()
    assert extract_orfs(rows, repo.src, serial, threads=1) == extract_orfs(
        rows, repo.src, parallel, threads=3
    )
    assert "no_complete_ORF" in (serial / "orf_review.tsv").read_text()


def test_invalid_orf_does_not_discard_rest_of_batch(tmp_path):
    good = "ATG" + "CAA" * 598 + "TAA"
    bad = "ATG" + "CAA" * 10 + "TAA"
    (tmp_path / "ORF_T.fasta").write_text(f">Q00000001\n{bad}\n>Q00000002\n{good}\n")
    valid, _, issues = read_batch(
        [("NZ123456", bad), ("NZ123457", good)],
        {"Q00000001": "NZ123456", "Q00000002": "NZ123457"},
        tmp_path,
    )
    assert valid == [("NZ123457", good)]
    assert issues[0][0] == "NZ123456" and issues[0][1].startswith("invalid_orf1")


def test_no_orf_accessions_are_recorded_but_unresolved_are_not(repo, tmp_path):
    from scanellome_db.acquisition import import_fasta
    from scanellome_db.pipeline import review
    from scanellome_db.application import apply_run

    source = tmp_path / "genomes.fa"
    source.write_text(">NZ123458\n" + "C" * 1900 + "\n")
    import_fasta(repo, "he", source, tmp_path / "input", host="Homo_sapiens")
    result = review(repo, tmp_path / "input", tmp_path / "output", threads=1)
    assert result["candidates"] == 0 and result["no_complete_orfs"] == ["NZ123458"]
    apply_run(repo, tmp_path / "output")
    assert "NZ123458\n" in (repo.src / "acc.csv").read_text()
