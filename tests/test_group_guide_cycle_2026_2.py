"""The temporary guide is an ordering hint. It never filters a species."""
from hashlib import sha256
import json
import random
import shutil
import subprocess
import time
from types import SimpleNamespace

import pytest

from scanellome_db.candidate_cycle import expanded_update
from scanellome_db.classify import Classifier
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.screening import group_guide as module
from scanellome_db.screening.phylogeny import NucleotideGuide
from scanellome_db.visualization.collect import canonical_fasta

import test_job_checkpoints as checkpoints
from test_job_checkpoints import jobs

G = GENERA["beta"]
A, B, NA = ["db_" + G + "-" + x for x in ("A", "B", "NA")]
Q = ("BB123456", "ACCTTA", UNCLASSIFIED, "BB123456")
TREE = "(R0:2,R1:2,(R2:0.1,Q0:0.1):1);"


def references():
    return SimpleNamespace(
        genera=[G], roots={G: [A, B, NA]},
        groups={G: {A: [("A", "Ref1", "TTAAAA"), ("A", "Ref2", "TTACCC")],
                    B: [("B", "Ref3", "GGGAAA")], NA: [("NA", "Ref4", "GGGTAA")]}},
        by_root={A: [("species_a", "Ref1", "TTAAAA")],
                 B: [("species_b", "Ref3", "GGGAAA")],
                 NA: [("species_na", "Ref4", "GGGTAA")]},
        species_genus={"species_a": G, "species_b": G, "species_na": G},
    )


def fake_tree(records, threads, deadline, tree=TREE):
    assert set(records) == {"R0", "R1", "R2", "Q0"}
    return {"molecule": "nt", "newick": tree,
            "tree_sha256": sha256(tree.encode()).hexdigest(),
            "input_sha256": sha256(canonical_fasta(records)).hexdigest()}


def test_guide_prioritizes_b_but_includes_a_and_na(tmp_path, monkeypatch):
    monkeypatch.setattr(module, "_infer", fake_tree)
    refs = references()
    guide = module.GroupGuide()
    guide.plan(refs, [Q], set(), tmp_path, 1)
    order = guide.order(G, *Q[:2], refs.roots[G], [A])
    assert order == [B, A, NA]
    guide.save(tmp_path)
    assert "patristic_distance\t" + B in (tmp_path / "group_preclassification.tsv").read_text()
    data = json.loads(next((tmp_path / "group_guides").glob("*.json")).read_text())
    assert data["references"]["R2"] == ["Ref3", B] and data["queries"]["Q0"] == Q[0]

    class Comparator:
        def compare_many(self, seqs, query, minimum):
            return [(95, 95, 100) if seq == "TTAAAA" else None for seq in seqs]

    classifier = Classifier(refs, Comparator(), {})
    classifier.exhaustive_groups = True
    classifier.group_guide = guide
    hits, species, reason, *_ = classifier.decide(*Q[:3])
    assert species == "species_a" and reason == "single_species"
    assert set(hits) == {"species_a"}
    assert list(classifier.scan_cache[Q[0]]) == [B, A, NA]
    assert guide.order(G, Q[0], "AACCTA", refs.roots[G], [A]) == [A]
    assert guide.used[G, Q[0]][3:5] == ("sequence_changed", "")


@pytest.mark.parametrize("reason", ["time_limit", "missing_group", "tools_unavailable",
                                    "tied_groups", "stale_tree", "tree_failed"])
def test_fallback_is_reported_and_does_not_invent_a_prediction(tmp_path, monkeypatch, reason):
    def infer(records, *args):
        if reason == "time_limit":
            raise subprocess.TimeoutExpired(["iqtree2"], 1)
        if reason == "missing_group":
            pytest.fail("Blocked reference used")
        if reason == "tied_groups":
            return fake_tree(records, *args, tree="(R0:1,R1:1,R2:1,Q0:1);")
        if reason == "stale_tree":
            return dict(fake_tree(records, *args), input_sha256="0" * 64)
        raise RuntimeError(reason)

    monkeypatch.setattr(module, "_infer", infer)
    guide = module.GroupGuide()
    blocked = {"Ref3"} if reason == "missing_group" else set()
    guide.plan(references(), [Q], blocked, tmp_path, 1)
    assert guide.order(G, *Q[:2], [A, B, NA], [A]) == [A]
    assert guide.used[G, Q[0]][3:] == (reason, "", ",".join([A, B, NA]))


def test_no_self_match_and_no_reuse_between_query_batches(tmp_path, monkeypatch):
    monkeypatch.setattr(module, "BATCH", 1)
    refs = references()
    refs.groups[G][B].append(("B", Q[0], "GTAAGG"))
    other = ("BB222222", "TGTAGG", G, "BB222222")

    def infer(records, *args):
        if records["Q0"] == Q[1]:
            assert "GTAAGG" not in records.values()
            return fake_tree(records, *args)
        raise RuntimeError("tools_unavailable")

    monkeypatch.setattr(module, "_infer", infer)
    guide = module.GroupGuide()
    guide.plan(refs, [Q, other], set(), tmp_path, 1)
    assert guide.order(G, *Q[:2], [A, B, NA], [A]) == [B, A, NA]
    assert guide.order(G, *other[:2], [A, B, NA], [A]) == [A]


def test_versioned_route_and_update_on_fresh_checkouts(jobs, repo, tmp_path, monkeypatch):
    assert not expanded_update(repo, [G], "2026.1")
    assert expanded_update(repo, [G], "2026.2")
    assert expanded_update(repo, [UNCLASSIFIED], None)
    monkeypatch.setenv("REQUEST_VERSION", "2026.2")
    checkpoints.test_update_on_fresh_checkouts_with_retry(jobs, repo, tmp_path, monkeypatch, "records")
    report = tmp_path / "assemble/scanellome/review/reports/group_preclassification.tsv"
    assert "0 ordered by IQ-TREE, 1 with the standard search order" in (tmp_path / "classify/summary").read_text()
    assert "NZ123456" in report.read_text() and "single_group" in report.read_text()


def test_real_guide_on_synthetic_input():
    if not (shutil.which("mafft") and (shutil.which("iqtree2") or shutil.which("iqtree"))):
        pytest.skip("MAFFT and IQ-TREE 2 required")
    rng = random.Random(819)
    codons = ("GCT", "AAG", "TAT", "CCA", "GAC", "CTC", "TTT", "GGA", "ACT", "CAA")
    base = [rng.choice(codons) for _ in range(120)]
    records = {}
    for name in ["R0", "R1", "R2", "R3", "R4", "Q0"]:
        copy = base[:]
        for i in rng.sample(range(len(copy)), 18):
            copy[i] = rng.choice(codons)
        records[name] = "ATG" + "".join(copy) + "TAA"
    result = module._infer(records, 1, time.monotonic() + 60)
    order = NucleotideGuide(result, records).order("Q0", [A, B], {"R0": A, "R1": B})
    assert order.reason in {"patristic_distance", "tied_groups"}
    assert set(order.groups) == {A, B}


def test_check_uses_inventory_only_and_summarizes_it(repo, tmp_path, monkeypatch):
    monkeypatch.chdir(repo.root)
    monkeypatch.setenv("REQUEST_MODE", "check")
    monkeypatch.setenv("REQUEST_VERSION", "2026.2")
    monkeypatch.setenv("REQUEST_GENERA", "primates")

    def main(argv):
        assert argv[0] == "download" and UNCLASSIFIED in argv and "--check" in argv
        assert "--family-survey" in argv
        folder = tmp_path / "prepare/scanellome/input"
        folder.mkdir()
        info = dict(family_survey=True, history_only_counts=dict(total=5, matched=2, in_reference_files=1))
        (folder / "snapshot.json").write_text(json.dumps(info))
        return 0

    monkeypatch.setattr(checkpoints.runner, "main", main)
    (tmp_path / "prepare").mkdir()
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "prepare/summary"))
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path / "prepare"))
    checkpoints.runner.run()
    assert "5 recorded, 2 found in searches, 1 in reference files" in (tmp_path / "prepare/summary").read_text()


def test_pending_inventory_survives_three_separate_jobs(jobs, tmp_path, monkeypatch):
    from test_family_collection_2026_2 import Client, record
    from scanellome_db import acquisition, candidate_cycle

    monkeypatch.setenv("REQUEST_GENERA", "beta unclassified")
    monkeypatch.setenv("REQUEST_VERSION", "2026.2")
    key = "BB123456.1"
    client = Client({key: record(key, "Sus scrofa")})

    def collect(repo, genera, output, **kwargs):
        assert kwargs["family_survey"]
        return acquisition.collect(repo, genera, output, client=client, **kwargs)

    monkeypatch.setattr(candidate_cycle, "collect", collect)
    first = jobs("prepare")
    assert "1 pending" in (tmp_path / "prepare/summary").read_text()
    second = jobs("classify", first)
    last, status = jobs("assemble", second)
    assert status["persist_ready"] == "true" and client.fetched == [key]
    assert "PENDING" in (last / "input/family_survey.tsv").read_text()
    registry = tmp_path / "assemble/checkout/src/accessions.tsv"
    assert key.split(".")[0] not in registry.read_text()
