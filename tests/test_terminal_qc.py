import csv
from pathlib import Path
from types import SimpleNamespace

import pytest

from scanellome_db import representatives
from scanellome_db.cli import main
from scanellome_db.terminal_qc import (
    Pair, _events, _neighbors, classify, screen, selected_alerts,
)


def group(n, tail, peer_tail, gap=(), start=0):
    return [Pair(str(i), start, tail, peer_tail, gap) for i in range(n)]


def test_only_concordant_votes_are_counted():
    p = group(3, 21, 20, ((60, -1),)) + group(2, 0, 0)
    assert classify(p) == ("possible_frameshift", 3, "60:-1")
    assert classify(group(5, 1, 2, ((60, -1),)))[0] == "no_signal"
    assert classify(group(2, 30, 15, ((60, 2),)))[0] == "insufficient_peers"
    assert classify(group(2, 28, 21, ((60, 1), (60, 1))) + group(3, 0, 0))[0] == "no_signal"
    assert classify(group(2, 28, 21, ((60, 1),)) + group(3, 0, 0))[0] == "no_signal"


@pytest.mark.parametrize("tail,other,start,flag", [
    (82,25,0,"long_c_terminus"), (0,30,0,"short_c_terminus"),
    (29,0,0,"no_signal"), (0,0,105,"short_n_terminus"),
])
def test_end_offsets(tail, other, start, flag):
    assert classify(group(5, tail, other, start=start)) == (flag, 0 if flag=="no_signal" else 5, "")


def test_only_nontriplets_in_last_fifth():
    hit = SimpleNamespace(
        traceback=SimpleNamespace(query="A"*8+"-A---AAAA", ref="A"*17),
        end_query=94, end_ref=99,
    )
    assert _events(hit, 100) == ((91,-1),)
    assert _events(hit, 125) == ()


def test_distinct_same_sequence_does_not_add_votes():
    dna = {"q":"A"*40, "u":"A"*40, "z":"C"+"A"*39, "v":"C"+"A"*39}
    assert list(_neighbors(["q"], list(dna), dna)) == [("q", ["v"])]


def test_reports_separate_legacy_from_current_and_do_not_edit(tmp_path):
    h = "AC000001,GENUS=Hetorquevirus,GROUP=n/a,SPECIES=test,GENOTYPE=n/a,HOST=test,ICTV=False"
    current = {"AC000001": (h, "ATGAAATAA")}
    kept = {"AC000001": (h, "ATGAAATA")}
    before = dict(current)
    result = screen(tmp_path, current, kept, set(), {}, 1)
    assert result["records"] == 2 and result["alerts"] == 1
    assert selected_alerts(tmp_path, kept, current) == 1
    assert selected_alerts(tmp_path, current, current) == 0
    assert current == before


def test_qc_only_never_clusters(repo,tmp_path,monkeypatch):
    def fail(*args, **kw):
        pytest.fail("QC must run before coverage or clustering")
    monkeypatch.setattr(representatives, "cluster", fail)
    monkeypatch.setattr(representatives, "coverage", fail)
    out = tmp_path / "screen"
    assert main(["representatives","he","--repo",str(repo.root),"--version","2026.1",
                 "--out",str(out),"--qc-only","--cdhit","not_installed"]) == 0
    folder = out / "Hetorquevirus"
    assert (folder/"precluster_review.tsv").exists()
    assert (folder/"precluster_terminal.tsv").exists()
    assert not list(folder.glob("*.fasta"))


def test_default_calls_qc_before_cluster(repo,tmp_path,monkeypatch):
    calls = []
    orig = representatives.screen
    def record(*args,**kw):
        calls.append("screen")
        return orig(*args,**kw)
    def cluster(*args,**kw):
        assert calls[0] == "screen"
        calls.append("cluster")
        return {}, {}
    monkeypatch.setattr(representatives, "screen", record)
    monkeypatch.setattr(representatives, "cluster", cluster)
    monkeypatch.setattr(representatives.shutil, "which", lambda _: str(Path(__file__)))
    representatives.build_representatives(repo, "Hetorquevirus", tmp_path/"normal", release="2026.1")
    assert calls == ["screen","cluster","cluster","cluster"]
