"""Exercise the candidate-site path from a committed snapshot to both rendered topologies."""

import json
from pathlib import Path
import re
import shutil

import pytest

from scanellome_db import dual_jobs as jobs
from scanellome_db.candidate_pages import encoded, sha256, plan
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.visualization.protein import translate_preview
from test_candidate_pages import GENUS, COMMIT, pages, snapshot_bundle, apply_plan
from test_candidate_tree import export


@pytest.fixture
def dispatch(repo, tmp_path, monkeypatch):
    monkeypatch.setattr(jobs.Repository, "revision", lambda self: COMMIT)
    monkeypatch.setenv("GITHUB_SHA", COMMIT)
    monkeypatch.setenv("GITHUB_OUTPUT", str(tmp_path / "outputs"))
    monkeypatch.setenv("SCANELLOME_IQ_CACHE", str(tmp_path / "cache"))
    monkeypatch.delenv("SCANELLOME_IQ_DEADLINE", raising=False)
    return ["--repo", str(repo.root), "--provenance", str(tmp_path / "provenance.json")]


def _call(*args):
    return jobs.main(list(map(str, args)))


def _snapshot():
    bundle = snapshot_bundle()
    files = bundle["files"]
    descriptor = json.loads(files["tree_snapshot.json"])
    descriptor["groups"] = {"A": 4}
    for name, key in (("representatives.fasta", "representatives_sha256"),
                      ("all_sequences.fasta", "all_sequences_sha256"), ("tree_snapshot.json", "tree_snapshot_sha256")):
        if name.endswith(".json"):
            files[name] = encoded(descriptor)
        else:
            files[name] = files[name].replace(b"GROUP=2", b"GROUP=1")
            descriptor["sha256"] = sha256(files[name])
        bundle["state"][key] = sha256(files[name])
    files["state.json"] = encoded(bundle["state"])
    bundle["state_sha256"] = sha256(files["state.json"])
    return bundle


def _mock_inference(monkeypatch):
    def run(argv, cwd, env, deadline, *, capture=False):
        if capture:
            return "v7.505" if argv[0] == "mafft" else "IQ-TREE multicore version 2.0.7"
        if argv[0] == jobs.sys.executable:
            job = Path(argv[-3])
            (job / "align.log").write_text("Strategy: FFT-NS-2")
            rows = [(k, translate_preview(s, k)) for k, s in read_fasta(job / "input.fa")]
            for index, label in enumerate(("aa", "codons")):
                write_fasta(job / f"aligned-{label}.fasta", [(k, p[index]) for k, p in rows])
        else:
            a, b, c, d = [k for k, s in read_fasta(cwd / "input.fa")]
            if argv[2] == "aligned-aa.fasta":
                b, c = c, b
            (cwd / "ml.treefile").write_text(f"(({a}:1,{b}:1)90/99:1,{c}:1,{d}:1);")
            (cwd / "ml.log").write_text("log")
            (cwd / "ml.iqtree").write_text("report")

    monkeypatch.setattr(jobs.shutil, "which", lambda tool: "/bin/" + tool)
    monkeypatch.setattr(jobs.inference.engine, "_run", run)


def test_current_to_paired_pages(dispatch, repo, tmp_path, monkeypatch, pages):
    state = _snapshot()
    monkeypatch.setattr(jobs, "load_candidate", lambda r, g: state if g == GENUS else None)
    source, matrix, results, out = (tmp_path / name for name in ("source", "matrix", "results", "trees"))
    assert _call("current", *dispatch, "--out", source, "--genus", "alpha") == 0
    assert _call("plan", *dispatch, "--input", source, "--out", matrix) == 0
    unit = "alphatorquevirus-group-a"
    job = matrix / unit
    assert sorted(x.name for x in matrix.iterdir()) == [unit, "plan.json"]
    assert "planned=true" in (tmp_path / "outputs").read_text()
    _mock_inference(monkeypatch)
    assert _call("align", "--work", job) == 0
    for molecule in ("nt", "aa"):
        separate = tmp_path / molecule
        shutil.copytree(job, separate, ignore=shutil.ignore_patterns("nt", "aa"))
        assert _call("infer", "--work", separate, "--molecule", molecule) == 0
        shutil.copytree(separate / molecule, job / molecule)
        if molecule == "nt":
            with pytest.raises(ValueError, match="Missing"):
                _call("pair", "--work", job, "--out", results / unit)
    results.mkdir()
    command = ["collect", *dispatch, "--input", source, "--plan", matrix, "--results", results, "--out", out]
    with pytest.raises(ValueError, match="Missing"):
        _call(*command)
    assert not out.exists()
    assert _call("pair", "--work", job, "--out", results / unit) == 0
    with pytest.raises(ValueError, match="Expected a candidate FastTree pair"):
        _call(*command, "--require-fasttree")
    assert not out.exists()
    assert _call(*command) == 0
    item = json.loads((out / "summary.json").read_bytes())["exports"][0]
    assert item["status"] == "ready" and item["group"] == "A"
    preview = out / item["preview"]
    assert 'id="iq-aa"' in preview.read_text()
    tree = json.loads(preview.with_name("tree.json").read_bytes())
    assert tree["aa_newick"] != tree["newick"]
    states = {GENUS: state}
    files = plan(pages, states, {GENUS: {"groups": {"A": tree}}}, latest_states=states,
                 producer_commit=COMMIT, web=True)
    doc = files["candidates/alphatorquevirus-a.html"].decode()
    companion = json.loads(re.search(r'id="iq-aa">([^<]+)</script>', doc)[1])
    assert companion["newick"] == tree["aa_newick"]
    assert "AA (LG+F+G4)" in companion["description"]
    assert "changes-aa-0.bin" in companion["comparison"]["parts"][0]["url"]
    for key in ("aa", "codons", "changes-0", "changes-aa-0"):
        assert f"candidates/data/alphatorquevirus-a/{key}.bin" in files
    for key in ("aa", "nt"):
        path = f"alphatorquevirus/representatives-{key}.fasta"
        assert files["candidates/" + path].count(b">") == 2
        assert path.encode() in files["candidates/index.html"]
    apply_plan(pages, files)
    from scanellome_db.github_auth import refresh_pages
    from scanellome_db.visualization.tree_assets import obsolete_assets
    def no_rebuild(record):
        pytest.fail("A UI refresh must reuse the verified mutation tables")
    monkeypatch.setattr("scanellome_db.visualization.render_pages.comparisons", no_rebuild)
    refreshed = refresh_pages(pages, current_states={GENUS: state["files"]["state.json"]}, web=True)
    assert b"changes-aa-0.bin" in refreshed["candidates/alphatorquevirus-a.html"]
    assert not obsolete_assets(pages, refreshed)
    unavailable = {GENUS: {"groups": {"A": {"iq_required": True, "error": "insufficient tips"}}}}
    files = plan(pages, states, unavailable, latest_states=states, producer_commit=COMMIT, web=True)
    assert b"insufficient tips" in files["candidates/alphatorquevirus-a.html"]
    assert "candidates/data/alphatorquevirus-a/changes-aa-0.bin" in obsolete_assets(pages, files)


def test_plan_rejects_wrong_revision_and_changed_unit(dispatch, tmp_path, export, monkeypatch):
    origin = tmp_path / "provenance.json"
    origin.write_text(json.dumps({"source_sha": "0" * 40}))
    matrix = tmp_path / "matrix"
    args = ["plan", *dispatch, "--input", export, "--out", matrix]
    with pytest.raises(ValueError, match="checkout"):
        _call(*args)
    origin.write_text(json.dumps({"source_sha": COMMIT}))
    assert _call(*args) == 0
    work = matrix / "alphatorquevirus-retained"
    monkeypatch.setenv("SCANELLOME_IQ_DEADLINE", "1")
    assert _call("align", "--work", work) == 75
    (work / "input.fa").write_text("stale")
    with pytest.raises(ValueError, match="checksum"):
        _call("align", "--work", work)


def test_small_groups_are_unavailable_without_fallback(dispatch, tmp_path, monkeypatch):
    state = snapshot_bundle()
    monkeypatch.setattr(jobs, "load_candidate", lambda r, g: state)
    source, matrix = tmp_path / "source", tmp_path / "matrix"
    _call("current", *dispatch, "--out", source, "--genus", "alpha")
    _call("plan", *dispatch, "--input", source, "--out", matrix)
    items = json.loads((matrix / "plan.json").read_bytes())["units"]
    assert [x["group"] for x in items] == ["A", "B"]
    assert all(x["error"] and x["sequences"] == 2 for x in items)
    assert "planned=false" in (tmp_path / "outputs").read_text()


def test_largest_unit_is_queued_first(dispatch, tmp_path, monkeypatch):
    def job(name, count):
        return (dict(unit=name, sequences=count, digest="a" * 64), None, b"input", None)
    catalog = {"group-a": job("group-a", 8), "group-b": job("group-b", 15), "whole": job("whole", 23)}
    monkeypatch.setattr(jobs, "_catalog", lambda *args: catalog)
    (tmp_path / "provenance.json").write_text("{}")
    assert _call("plan", *dispatch, "--input", tmp_path, "--out", tmp_path / "plan") == 0
    line = next(x for x in (tmp_path / "outputs").read_text().splitlines() if x.startswith("matrix="))
    matrix = json.loads(line.split("=", 1)[1])
    assert [row["unit"] for row in matrix["include"]] == ["whole", "group-b", "group-a"]
