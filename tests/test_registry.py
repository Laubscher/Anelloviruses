import pytest

from scanellome_db.acquisition import select_inputs
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import migrate_bytes, parse, update_bytes
from scanellome_db.core import accession, read_fasta


def test_migration_keeps_source_conflicts_and_unknowns(repo):
    existing = accession(
        read_fasta(next(repo.src.glob("db_Hetorquevirus-*/*/*.fasta")))[0][0]
    )
    with (repo.src / "acc.csv").open("a") as f:
        f.write("TTMV10-MN123456\nMN123456.1\n")
    lists = repo.src / "AC_list"
    (lists / "AC_badORF.txt").write_text(existing + "\nPP123456\n")
    (lists / "AC_recombinant_suspect.txt").write_text("PP123456\n")
    repo.curation.write_text(
        "accession\tstatus\treason\nPP123456\tdeferred\tmanual_review\n"
    )
    table = parse(migrate_bytes(repo.root))
    assert table[existing].in_database and table[existing].status == "excluded"
    assert (
        table["MN123456"].reason == "unknown"
        and table["MN123456"].status == "history_only"
    )
    assert "TTMV10-MN123456" not in table
    assert table["PP123456"].status == "deferred"
    assert set(table["PP123456"].reason.split("|")) == {
        "invalid_orf",
        "suspected_recombinant",
        "manual_review",
    }


def test_duplicate_registry_rows_fail(repo):
    data = migrate_bytes(repo.root)
    with pytest.raises(ValueError, match="duplicate"):
        parse(data + data.splitlines(keepends=True)[1])


def test_registry_skips_known_records_and_preserves_reasons(repo):
    pending = [
        ["XY234567", "review", "suspected_recombinant"],
        ["AB123456", "excluded", "too_short"],
        ["XY123456", "excluded", "too_many_ns"],
    ]
    data = update_bytes(migrate_bytes(repo.root), set(), set(), {"XX123456"}, pending)
    (repo.src / "accessions.tsv").write_bytes(data)
    info = {
        "genera": ["Example"],
        "searches": {
            "Example": {
                "all": {
                    "ids": [
                        "XY234567.1",
                        "XY123456",
                        "AB123456",
                        "XX123456",
                        "NEW123456",
                    ]
                },
                "patent": {"ids": []},
                "synthetic": {"ids": []},
            }
        },
    }
    work, log = select_inputs(repo, info, CurationPolicy.load(repo.curation))
    assert work == {"Example": ["NEW123456"]}
    assert ("Example", "XY234567.1", "review", "suspected_recombinant") in log
    assert ("Example", "XY123456", "excluded", "too_many_ns") in log
    assert ("Example", "AB123456", "excluded", "too_short") in log
    assert parse(data)["XX123456"].reason == "no_complete_orf1"
