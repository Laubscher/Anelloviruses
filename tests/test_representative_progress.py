import csv
from pathlib import Path
import random
import shutil
import sys
from types import SimpleNamespace

import pytest

from scanellome_db import representatives as reps


def record(key, sequence, species="s1"):
    header = f"{key},GENUS=Hetorquevirus,GROUP=n/a,SPECIES={species},GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True"
    return header, sequence


@pytest.mark.parametrize("threads", [1, 4])
def test_progress_counts_finished_candidates_and_first_matching_pair(threads, monkeypatch, capsys):
    monkeypatch.setattr(reps, "make_aligner", lambda: SimpleNamespace(align=lambda ref, seq: [ref]))
    monkeypatch.setattr(reps, "identity", lambda ref: {"one": 0.91, "two": 1.0}[ref])
    old = {"R0": record("R0", "x"), "R1": record("R1", "one"), "R2": record("R2", "two")}
    incoming = {str(i): record(str(i), "abc") for i in range(500)}
    incoming["B"] = record("B", "abc", "s2")
    scores = reps.coverage(incoming, old, threads=threads)
    assert list(scores) == list(incoming)
    assert all(scores[str(i)] == (0.91, "R1") for i in range(500))
    assert scores["B"] == (0.0, "")
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 3
    assert "0/501 sequences, 501 remaining" in lines[0]
    assert "500/501 sequences, 1 remaining" in lines[1]
    assert "501/501 sequences, 0 remaining, 500 covered, 1 for clustering" in lines[2]
    assert "1000 pairs checked, 500 alignments" in lines[2]


def test_timer_reports_pairs_during_a_long_candidate(monkeypatch, capsys):
    now = 0
    monkeypatch.setattr(reps, "monotonic", lambda: now)

    def identity(_):
        nonlocal now
        now += 15
        return 0.5

    monkeypatch.setattr(reps, "identity", identity)
    monkeypatch.setattr(reps, "make_aligner", lambda: SimpleNamespace(align=lambda *_: [None]))
    old = {str(i): record(str(i), "abc") for i in range(3)}
    scores = reps.coverage({"A": record("A", "abc")}, old)
    assert scores == {"A": (0.5, "0")}
    start, update, end = capsys.readouterr().out.splitlines()
    assert "0/1 sequences" in start
    assert "0/1 sequences" in update and "2 pairs checked, 2 alignments, elapsed 0:00:30" in update
    assert "1/1 sequences" in end and "3 pairs checked, 3 alignments, elapsed 0:00:45" in end


@pytest.mark.parametrize("prefilter", [True, False])
def test_prefilter_counts_pairs_separately_from_full_alignments(prefilter, monkeypatch, capsys):
    def edit_distance(a, b, k):
        return {"editDistance": 0 if a == b else -1}

    module = SimpleNamespace(align=edit_distance) if prefilter else None
    monkeypatch.setitem(sys.modules, "edlib", module)
    old = {"R1": record("R1", "C" * 50), "R2": record("R2", "A" * 50)}
    incoming = {"A": record("A", "A" * 50)}
    assert reps.coverage(incoming, old, threshold_only=True) == {"A": (1.0, "R2")}
    end = capsys.readouterr().out.splitlines()[-1]
    assert f"2 pairs checked, {1 if prefilter else 2} alignments" in end


def test_empty_and_skipped_passes(tmp_path, capsys):
    assert reps.coverage({}, {}, threads=2) == {}
    assert reps.cluster({}, 0.91, tmp_path, "new91", "missing") == ({}, {})
    batch = {"A": record("A", "abc")}
    assert reps.cluster(batch, 0.92, tmp_path, "old92", "missing", protected={}) == (batch, {})
    assert reps.cluster({}, 0.92, tmp_path, "new92", "missing") == ({}, {})
    lines = capsys.readouterr().out.splitlines()
    assert len(lines) == 4 and "0/0 sequences, 0 remaining" in lines[0]
    for index in (1, 2, 3):
        assert lines[index].startswith(f"CD-HIT {index}/3") and "skipped" in lines[index]


def test_cluster_reports_verified_output(tmp_path, capsys):
    tool = shutil.which("cd-hit-est")
    if tool is None:
        pytest.skip("CD-HIT unavailable")
    batch = {"AC123456": record("AC123456", "ACGT" * 200)}
    chosen, links = reps.cluster(batch, 0.91, tmp_path, "new91", tool)
    assert chosen == batch and links == {"AC123456": "AC123456"}
    start, end = capsys.readouterr().out.splitlines()
    assert start.startswith("CD-HIT 1/3") and "input 1" in start
    assert end.startswith("CD-HIT 1/3") and "output 1 of 1, elapsed" in end


def test_failed_pass_has_no_success_message(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(reps.subprocess, "run", lambda *a, **kw: SimpleNamespace(returncode=1, stdout="stop"))
    with pytest.raises(ValueError, match="CD-HIT failed"):
        reps.cluster({"A": record("A", "abc")}, 0.92, tmp_path, "new92", "broken")
    text = capsys.readouterr().out
    assert "CD-HIT 3/3" in text and "output" not in text


@pytest.fixture
def mixed_records():
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    seq = "".join(random.Random(17).choices("ACGT", k=1200))
    return {
        "AC123451": record("AC123451", seq, "s1"),
        "AC123452": record("AC123452", seq[:-1], "s1"),
        "AC123453": record("AC123453", seq[:-2], "s2"),
        "AC123454": record("AC123454", seq[:-3], "s2"),
    }


@pytest.mark.parametrize("label,threshold", [("new91", 0.91), ("new92", 0.92)])
def test_candidate_pass_reclusters_without_crossing_species(tmp_path, mixed_records, label, threshold):
    audit = []
    chosen, links = reps.cluster(mixed_records, threshold, tmp_path, label, "cd-hit-est", audit=audit)
    assert chosen == {a: mixed_records[a] for a in ("AC123451", "AC123453")}
    assert links == {
        "AC123451": "AC123451", "AC123452": "AC123451",
        "AC123453": "AC123453", "AC123454": "AC123453",
    }
    assert sorted(audit) == [
        (label, "AC123453", "s2", "AC123451", "s1"),
        (label, "AC123454", "s2", "AC123451", "s1"),
    ]


def test_candidate_pass_keeps_each_species_protected_representative(tmp_path, mixed_records):
    seq = mixed_records["AC123451"][1]
    protected = {"AC123455": record("AC123455", seq, "s1"), "AC123456": record("AC123456", seq, "s2")}
    original = protected.copy()
    batch = {a: mixed_records[a] for a in ("AC123451", "AC123453")}
    audit = []
    chosen, links = reps.cluster(batch, 0.92, tmp_path, "old92", "cd-hit-est-2d", protected=protected, audit=audit)
    assert not chosen and protected == original
    assert links["AC123451"] == "AC123455" and links["AC123453"] == "AC123456"
    assert all(links[key] == key for key in protected)
    assert audit in (
        [("old92", "AC123453", "s2", "AC123455", "s1")],
        [("old92", "AC123451", "s1", "AC123456", "s2")],
    )


def test_candidate_without_a_same_species_representative_is_retained(tmp_path, mixed_records):
    protected = {"AC123451": mixed_records["AC123451"]}
    batch = {"AC123453": mixed_records["AC123453"]}
    audit = []
    chosen, links = reps.cluster(batch, 0.92, tmp_path, "old92", "cd-hit-est-2d", protected=protected, audit=audit)
    assert chosen == batch and "AC123453" not in links
    assert audit == [("old92", "AC123453", "s2", "AC123451", "s1")]


def test_standalone_pass_still_rejects_cross_species_clusters(tmp_path, mixed_records):
    with pytest.raises(ValueError, match="Cross-species"):
        reps.cluster(mixed_records, 0.91, tmp_path, "new91", "cd-hit-est")


def test_incomplete_cluster_cannot_trigger_species_retry(tmp_path, mixed_records, monkeypatch):
    def incomplete(cmd, **kwargs):
        output = Path(cmd[cmd.index("-o") + 1])
        reps.write_records(output, {"AC123451": mixed_records["AC123451"]})
        Path(str(output) + ".clstr").write_text(
            ">Cluster 0\n0 1200nt, >AC123451,... *\n1 1198nt, >AC123453,... at +/100%\n"
        )
        return SimpleNamespace(returncode=0, stdout="")

    monkeypatch.setattr(reps.subprocess, "run", incomplete)
    audit = []
    with pytest.raises(ValueError, match="Incomplete clustering output"):
        reps.cluster(mixed_records, 0.91, tmp_path, "new91", "cd-hit-est", audit=audit)
    assert audit == []


def test_rejected_links_reported_without_changing_assignments(repo, tmp_path, mixed_records):
    genus = "Hetorquevirus"
    baseline = repo.fasta / f"{genus}_2025.3.fasta"
    original = baseline.read_bytes()
    _, sequence = reps.read_fasta(baseline)[0]
    for i in (2, 3):
        folder = repo.src / f"db_{genus}-NA" / f"{genus}-hominid{i}"
        folder.mkdir()
        key = f"AC12345{i}"
        reps.plain_fasta(folder / f"{key}.fasta", [(key, sequence)])
        with (repo.src / "lookUpTable/ICTV.csv").open("a") as stream:
            stream.write(f"{folder.name},True\n")
    out = tmp_path / "export"
    summary = reps.build_representatives(repo, genus, out, release="2026.1", candidate_mode=True)
    with (out / "cluster_conflicts.tsv").open() as report:
        conflicts = list(csv.DictReader(report, delimiter="\t"))
    assert len(conflicts) == summary["rejected_cross_species_links"] == 4
    assert [row["pass"] for row in conflicts] == ["new91", "old92", "old92", "new92"]
    assert all(row["species"] != row["representative_species"] for row in conflicts)
    with (out / "decisions.tsv").open() as report:
        decisions = list(csv.DictReader(report, delimiter="\t"))
    assert len(decisions) == 2
    assert all(row["accession"] == row["final_representative"] for row in decisions)
    assert summary["added_representatives"] == 2 and summary["removed_representatives"] == 0
    assert baseline.read_bytes() == original
    assert (out / f"{genus}_2026.1.fasta").read_bytes().startswith(original)
    assert not any((out / "clusters" / f"{name}.out.fa.clstr").exists()
                   for name in ("new91", "old92", "new92"))
