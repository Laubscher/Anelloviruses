"""Fixed representatives and derived labels in incremental candidate exports."""
import csv
import json
from pathlib import Path
import shutil

import pytest

from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_links import rank_members
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import read_fasta, write_fasta, records
from scanellome_db.metadata import fields
from scanellome_db.registry import migrate_bytes


GENUS = "Hetorquevirus"


def sequence(n):
    return "ATG" + "CAG" * n + "CAA" * (598 - n) + "TAA"


def test_regular_refresh_corrects_first_hit_before_inheritance(repo, tmp_path):
    pytest.importorskip("parasail")
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    header, _ = read_fasta(published)[0]
    first = header.split(",")[0]
    other = header.replace(first + ",", "XY123451,")
    write_fasta(published, [(header.replace("GENOTYPE=n/a", "GENOTYPE=G1"), sequence(162)),
                            (other.replace("GENOTYPE=n/a", "GENOTYPE=G2"), sequence(36))])
    raw = published.read_bytes()
    for key, n in [(first, 162), ("XY123451", 36), ("XY123452", 0)]:
        write_fasta(folder / (key + ".fasta"), [(key, sequence(n))])
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))

    def refresh(name, version):
        result = candidate_cycle(repo, ["he"], tmp_path / name, version=version, refresh_only=True)
        assert result["status"] == "ready", result
        bundle = load_candidate(repo, GENUS)
        assert bundle["files"]["representatives.fasta"] == published.read_bytes() == raw
        return bundle, Path(result["exports"][0]["export"])

    legacy, _ = refresh("legacy", "2026.1")
    assert json.loads(legacy["files"]["members.json"])["XY123452"]["representative"] == first
    write_fasta(folder / "XY123453.fasta", [("XY123453", sequence(0))])
    after, export = refresh("migrate", "2026.2")
    members = json.loads(after["files"]["members.json"])
    tags = {h.split(",")[0]: fields(h) for h, s in records(after["files"]["all_sequences.fasta"].decode())}
    for key in ("XY123452", "XY123453"):
        assert members[key]["representative"] == "XY123451"
        assert tags[key]["GENOTYPE"] == "G2"
    with (export / "member_links.tsv").open() as stream:
        audit = list(csv.DictReader(stream, delimiter="\t"))
    assert len(audit) == 2
    assert all((r["initial_identity_pct"], r["final_identity_pct"]) == ("91.000000", "98.000000")
               for r in audit)
    with (export / "decisions.tsv").open() as stream:
        decision, = csv.DictReader(stream, delimiter="\t")
    assert decision["accession"] == "XY123453" and decision["final_representative"] == "XY123451"
    assert decision["decision"] == "closest_representative"
    again, repeated = refresh("repeat", "2026.2")
    assert again["state_sha256"] == after["state_sha256"]
    summary = json.loads((repeated / "run.json").read_text())["summary"]
    assert summary["member_link_changes"] == 0 and summary["member_cache_hits"] == 4
    assert refresh("repeat", "2026.2")[0]["state_sha256"] == again["state_sha256"]
    (repeated / "member_links.tsv").write_text("changed")
    with pytest.raises(ValueError, match="no longer matches"):
        refresh("repeat", "2026.2")


def panel():
    current, reps, members = {}, {}, {}
    for key, group, species, leader in (("A1", "A", "s", "A1"), ("B1", "A", "s", "B1"),
                                        ("C1", "A", "t", "C1"), ("D1", "B", "s", "D1"),
                                        ("X1", "A", "s", "A1"), ("Y1", "A", "s", "B1")):
        record = (f"{key},GENUS={GENUS},GROUP={group},SPECIES={species},GENOTYPE=n/a,HOST=n/a,ICTV=True",
                  sequence(1 if key in ("A1", "B1") else 0))
        current[key] = record
        if key == leader:
            reps[key] = record
        members[key] = dict(status="eligible", representative=leader, sequence_sha256=sha(record[1].encode()))
    return current, reps, members


def test_keep_previous_link_on_ties_and_never_cross_group_or_species(tmp_path):
    pytest.importorskip("parasail")
    current, reps, members = panel()
    prior = {"X1": {"representative": "B1"}}
    summary = rank_members(tmp_path, GENUS, current, reps, members, prior, tmp_path)
    assert summary["member_comparisons"] == 4
    assert members["X1"]["representative"] == members["Y1"]["representative"] == "B1"
    assert all(members[key]["representative"] == key for key in reps)


@pytest.mark.parametrize("problem", ["missing", "changed", "invalid"])
def test_incomplete_panel_is_reported_without_promoting_or_moving_members(tmp_path, problem):
    current, reps, members = panel()
    if problem == "missing":
        del members["B1"]
    elif problem == "changed":
        members["B1"]["sequence_sha256"] = "0" * 64
    else:
        reps["B1"] = (reps["B1"][0], "INVALID")
        members["B1"]["sequence_sha256"] = sha(b"INVALID")
    before = json.dumps(members)
    result = rank_members(tmp_path, GENUS, current, reps, members, {}, tmp_path)
    assert json.dumps(members) == before and result["member_link_review"] == 2
    assert result["member_comparisons"] == 0 and not (tmp_path / "work").exists()


def test_exclusions_holds_and_pending_links_are_out_of_scope(tmp_path):
    current, reps, members = panel()
    members["X1"]["status"] = "excluded"
    members["Y1"]["status"] = "review"
    members["Z1"] = dict(status="eligible", representative=None, pending_representative="P1")
    before = json.dumps(members)
    result = rank_members(tmp_path, GENUS, current, reps, members, {}, tmp_path)
    assert json.dumps(members) == before and result["member_link_review"] == result["member_comparisons"] == 0


@pytest.mark.parametrize("pending", [False, True])
def test_partial_panel_suggestions_are_separate_from_assignments_and_annotations(tmp_path, pending):
    pytest.importorskip("parasail")
    from scanellome_db import candidate_annotations as annotations
    current, reps, members = panel()
    for key, changes in (("A1", 8), ("B1", 1), ("E1", 0)):
        header = current["A1"][0].replace("A1,", key + ",").replace("GENOTYPE=n/a", "GENOTYPE=G1")
        current[key] = reps[key] = (header, sequence(changes))
        members[key] = dict(representative=key, status="eligible", sequence_sha256=sha(sequence(changes).encode()))
    members["Y1"]["representative"] = "E1"
    if pending:
        del reps["E1"]
        members["E1"]["status"] = "excluded"
        members["Y1"].update(representative=None, pending_representative="E1")
    else:
        del members["E1"]
    held = set()
    before = json.dumps(members)
    summary = rank_members(tmp_path, GENUS, current, reps, members, {}, tmp_path, review_links=held,
                           pending_representatives={"E1"} if pending else ())
    assert json.dumps(members) == before
    assert held == ({"X1"} if pending else {"X1", "Y1"})
    assert summary["member_comparisons"] == 2 and summary["member_link_suggestions"] == 1
    assert summary["member_link_review"] == len(held) and summary["member_link_changes"] == 0
    with (tmp_path / "member_links.tsv").open() as stream:
        report = {row["accession"]: row for row in csv.DictReader(stream, delimiter="\t")}
    assert report.keys() == held
    assert report["X1"]["final_representative"] == "A1"
    assert report["X1"]["suggested_representative"] == "B1"
    assert report["X1"]["unverified_representatives"] == "E1"
    if not pending:
        assert report["Y1"]["status"] == "review_unverified_representative"
        assert report["Y1"]["suggested_representative"] == ""
    for key in held:
        members[key]["link_review"] = True
    ledger = annotations.empty_annotations(GENUS)
    rows, _, _ = annotations.apply_rules(GENUS, current, reps, members, ledger, inherit=True)
    assert rows["X1"] == current["X1"] and rows["Y1"] == current["Y1"]
    ledger["rules"]["A1"] = dict(field="GENOTYPE", value="G3", **annotations._context(reps["A1"]))
    rows, _, saved = annotations.apply_rules(GENUS, current, reps, members, ledger, inherit=True)
    assert rows["X1"] == current["X1"] and "A1" in saved["conflicts"]
    rows, _, saved = annotations.apply_rules(GENUS, current, reps, members, ledger, inherit=True, reviewed={"A1"})
    assert fields(rows["X1"][0])["GENOTYPE"] == "G3"
    rows, _, _ = annotations.apply_rules(GENUS, current, reps, members, saved, inherit=True, fresh_source=True)
    assert fields(rows["X1"][0])["GENOTYPE"] == "G3"


def test_single_valid_representative_also_has_a_direct_measurement(tmp_path):
    current, reps, members = panel()
    for table in (current, reps, members):
        del table["B1"]
    del members["Y1"]
    before = json.dumps(members)
    summary = rank_members(tmp_path, GENUS, current, reps, members, {}, tmp_path)
    assert summary["member_comparisons"] == 1
    assert summary["member_link_changes"] == summary["member_link_review"] == 0
    assert json.dumps(members) == before
    with (tmp_path / "member_links.tsv").open() as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert row["accession"] == "X1" and row["final_representative"] == "A1"
    assert row["status"] == "retained"
    assert row["initial_identity_pct"] == row["final_identity_pct"]
    assert 0 < float(row["final_identity_pct"]) < 100
