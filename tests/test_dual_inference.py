"""Synthetic alignment and inference fixtures. Never call tools on repository data."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time

import pytest

from scanellome_db.visualization import dual_inference as dual


NT = "((A:1,B:1)92.5/98:0.1,C:1,D:1);"
AA = "((A:1,C:1)90/99:0.4,B:1,D:1);"


@pytest.fixture
def folder(tmp_path, monkeypatch):
    path = tmp_path / "job"
    path.mkdir()
    (path / "input.fa").write_text("".join(f">{k}\nATGGGCTAG\n" for k in "ABCD"))
    monkeypatch.setenv("SCANELLOME_IQ_CACHE", str(tmp_path / "cache"))
    monkeypatch.delenv("SCANELLOME_IQ_DEADLINE", raising=False)
    return path


@pytest.fixture
def tools(monkeypatch):
    for k in ("GH_TOKEN", "GITHUB_TOKEN", "NCBI_API_KEY", "GITHUB_OUTPUT"):
        monkeypatch.setenv(k, "do-not-pass")
    monkeypatch.setattr(dual.shutil, "which", lambda name: "/bin/" + name)
    fake = dict(calls=[], pause=None, version="2.0.7", mafft="v7.505")

    def execute(argv, cwd, env, deadline, *, capture=False):
        assert "do-not-pass" not in env.values()
        if capture:
            if argv[0] == "mafft":
                return fake["mafft"]
            return "IQ-TREE multicore version " + fake["version"]
        if argv[0] == sys.executable:
            fake["calls"].append("alignment")
            if fake["pause"] == "alignment":
                raise subprocess.TimeoutExpired(argv, 1)
            job = Path(argv[-3])
            (job / "align.log").write_text("Strategy:\nFFT-NS-2")
            (job / "aligned-codons.fasta").write_text("".join(f">{k}\nATGGGC\n" for k in "ABCD"))
            (job / "aligned-aa.fasta").write_text("".join(f">{k}\nMG\n" for k in "ABCD"))
            return
        molecule = "nt" if argv[2] == "aligned-codons.fasta" else "aa"
        assert argv[1:] == dual.engine.arguments(molecule, 2, 20261219)
        assert (cwd / argv[2]).is_file()
        fake["calls"].append(molecule)
        if fake["pause"] == molecule:
            (cwd / "ml.ckp.gz").write_bytes(b"checkpoint")
            raise subprocess.TimeoutExpired(argv, 1)
        (cwd / "ml.log").write_text("log")
        (cwd / "ml.iqtree").write_text("report")
        (cwd / "ml.treefile").write_text((NT if molecule == "nt" else AA) + "\n")

    monkeypatch.setattr(dual.engine, "_run", execute)
    return fake


def test_independent_jobs_can_assemble_offline(folder, tools, tmp_path, monkeypatch):
    dual.align_job(folder, 1, translation="protein-x")
    joined = tmp_path / "pair"
    shutil.copytree(folder, joined)
    for molecule in ("aa", "nt"):
        job = tmp_path / molecule
        shutil.copytree(folder, job)
        dual.molecule_job(job, 2, molecule=molecule)
        assert not (job / "iq.json").exists()
        shutil.copytree(job / molecule, joined / molecule)
    monkeypatch.setattr(dual.engine, "_run", None)
    meta = dual.pair_job(joined, 2)
    assert tools["calls"] == ["alignment", "aa", "nt"]
    assert json.loads((joined / "iq.json").read_text()) == meta
    assert meta["version"] == "2.0.7"
    assert meta["models"] == {"nt": "GTR+F+G4", "aa": "LG+F+G4"}
    assert meta["sh_alrt"] == meta["ufboot"] == 1000
    assert meta["tree_sha256"]["nt"] == hashlib.sha256(NT.encode()).hexdigest()
    assert (joined / "tree.nwk").read_text() == NT
    assert (joined / "tree-aa.nwk").read_text() == AA


def test_reuse_across_annotation_changes_but_not_tool_and_policy_changes(folder, tools):
    def pair(mode="strict"):
        return dual.infer_pair(folder, 2, translation=mode)

    original = pair()
    (folder / "metadata.json").write_text("changed annotations")
    assert pair() == original
    assert tools["calls"] == ["alignment", "nt", "aa"]
    tools.update(version="2.4.1")
    pair()
    assert tools["calls"][3:] == ["nt", "aa"]
    tools.update(mafft="v7.526")
    pair()
    pair("public")
    assert tools["calls"][5:] == ["alignment", "nt", "aa"] * 2


@pytest.mark.parametrize("pause", ["alignment", "aa"])
def test_recovery_from_deadline(folder, tools, pause):
    tools["pause"] = pause
    with pytest.raises(TimeoutError):
        dual.infer_pair(folder, 2, translation="protein-x")
    assert not (folder / "iq.json").exists() and not (folder / "tree.nwk").exists()
    if pause == "aa":
        with pytest.raises(ValueError, match="result"):
            dual.pair_job(folder, 2)
    tools["pause"] = None
    dual.infer_pair(folder, 2, translation="protein-x")
    assert tools["calls"] == (["alignment", "alignment", "nt", "aa"] if pause == "alignment"
                              else ["alignment", "nt", "aa", "aa"])


@pytest.mark.parametrize("path", ["input.fa", "aligned-aa.fasta", "aligned-codons.fasta",
                                  "nt/tree.nwk", "aa/tree.nwk"])
def test_reject_tampered_artifacts_before_publishing(folder, tools, path):
    dual.align_job(folder, 2, translation="public")
    for molecule in dual.ALIGNMENTS:
        dual.molecule_job(folder, 2, molecule=molecule)
    source = folder / path
    source.write_bytes(source.read_bytes().replace(b"C", b"A", 1) + b"A")
    with pytest.raises(ValueError):
        dual.pair_job(folder, 2)
    assert not (folder / "iq.json").exists()


def test_mismatched_accessions_rejected_even_after_rehash(folder, tools):
    dual.align_job(folder, 2, translation="public")
    for molecule in dual.ALIGNMENTS:
        dual.molecule_job(folder, 2, molecule=molecule)
    bad = AA.replace("D:1", "E:1").encode()
    (folder / "aa/tree.nwk").write_bytes(bad)
    result = folder / "aa/result.json"
    row = json.loads(result.read_text())
    row["tree_sha256"] = hashlib.sha256(bad).hexdigest()
    result.write_text(json.dumps(row))
    with pytest.raises(ValueError, match="tips"):
        dual.pair_job(folder, 2)


def test_bad_cache_timeout_and_unsupported_data(folder, tools, monkeypatch):
    monkeypatch.setenv("SCANELLOME_IQ_CACHE", "relative-cache")
    with pytest.raises(ValueError, match="absolute"):
        dual.align_job(folder, 2, translation="public")
    monkeypatch.setenv("SCANELLOME_IQ_DEADLINE", str(time.time() - 1))
    with pytest.raises(TimeoutError):
        dual.infer_pair(folder, 2, translation="public")
    monkeypatch.delenv("SCANELLOME_IQ_DEADLINE")
    (folder / "input.fa").write_text(">A\nATGGCTTAG\n>B\nATGGCTTAG\n>C\nATGGCTTAG\n")
    with pytest.raises(ValueError, match="four unique"):
        dual.infer_pair(folder, 2, translation="public")
    assert not tools["calls"]


def test_rejected_misaligned_triplets_even_when_ungapped_data_matches(folder):
    (folder / "aligned-aa.fasta").write_text(">A\nM-G\n>B\nMG-\n")
    codons = folder / "aligned-codons.fasta"
    codons.write_text(">A\nATG---GGC\n>B\nATGGGC---\n")
    records = {"A": "ATGGGCTAG", "B": "ATGGGCTAG"}
    dual._check_projection(folder, records, "strict")
    codons.write_text(">A\nATGGGC---\n>B\nATGGGC---\n")
    with pytest.raises(ValueError, match="codon projection"):
        dual._check_projection(folder, records, "strict")


def test_cache_corruption_and_wrong_tool_version_not_reused(folder, tools, tmp_path):
    dual.infer_pair(folder, 2, translation="protein-x")
    cached = next((tmp_path / "cache/nt").glob("*/ml.treefile"))
    cached.write_text(AA)
    with pytest.raises(ValueError, match="results changed"):
        dual.molecule_job(folder, 2, molecule="nt")
    tools["version"] = "3.1.0"
    with pytest.raises(RuntimeError, match="IQ-TREE 2"):
        dual.molecule_job(folder, 2, molecule="nt")
    assert tools["calls"] == ["alignment", "nt", "aa"]
