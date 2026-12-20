from pathlib import Path
import subprocess
import sys

import pytest

from scanellome_db import iq_engine as iq


NEWICK = "((A:1,B:1)92.5/98:0.1,C:1,D:1);"
PARAMS = dict(molecule="nt", threads=2, seed=81, seconds=900)


@pytest.fixture
def work(tmp_path):
    (tmp_path / "input.fa").write_text("".join(f">{n}\nATGGGCTAG\n" for n in "ABCD"))
    return tmp_path


def fake_tools(monkeypatch, work, *, timeout=None, version="2.0.7"):
    monkeypatch.setenv("GH_TOKEN", "test-secret")
    monkeypatch.setenv("NCBI_API_KEY", "test-secret")
    monkeypatch.setattr(iq.shutil, "which", lambda name: "/bin/" + name)
    calls = []

    def execute(argv, cwd, env, deadline, *, capture=False):
        assert "test-secret" not in env.values()
        if capture:
            return "v7.505" if argv[0] == "mafft" else "IQ-TREE multicore version " + version
        calls.append(argv)
        if argv[0] == sys.executable:
            (work / "aligned-aa.fasta").write_text("protein")
            (work / "aligned-codons.fasta").write_text("DNA")
        else:
            (work / "ml.log").write_text("log")
            if timeout == "checkpoint":
                (work / "ml.ckp.gz").write_bytes(b"checkpoint")
            if timeout:
                raise subprocess.TimeoutExpired(argv, 1)
            (work / "ml.treefile").write_text(NEWICK)
            (work / "ml.iqtree").write_text("report")

    monkeypatch.setattr(iq, "_run", execute)
    return calls


@pytest.mark.parametrize("kind,filename,model", [
    ("nt", "aligned-codons.fasta", "GTR+F+G4"),
    ("aa", "aligned-aa.fasta", "LG+F+G4"),
])
def test_free_ml_search_and_validated_cache(work, monkeypatch, kind, filename, model):
    calls = fake_tools(monkeypatch, work)
    args = dict(PARAMS, molecule=kind)
    assert iq.infer(work, **args)
    assert iq.infer(work, **args)
    assert len(calls) == 2
    argv = calls[1]
    assert argv[argv.index("-s") + 1] == filename
    assert argv[argv.index("-m") + 1] == model
    assert argv[argv.index("-B") + 1] == argv[argv.index("--alrt") + 1] == "1000"
    assert "-bnni" in argv
    assert not {"-g", "-t", "-te", "--redo", "--fast"} & set(argv)
    (work / "ml.treefile").write_text("not the original tree")
    with pytest.raises(ValueError, match="results changed"):
        iq.infer(work, **args)


@pytest.mark.parametrize("with_checkpoint", [True, False])
def test_retry_deadline_preserves_alignment(work, monkeypatch, with_checkpoint):
    (work / "notes.txt").write_text("untouched")
    first = fake_tools(monkeypatch, work, timeout="checkpoint" if with_checkpoint else "early")
    assert iq.infer(work, **PARAMS) is False
    assert (work / "ml.log").exists() == with_checkpoint
    assert (work / "notes.txt").read_text() == "untouched"
    second = fake_tools(monkeypatch, work)
    assert iq.infer(work, **PARAMS)
    assert second == [first[-1]]


def test_incompatible_job_cannot_reuse_checkpoint(work, monkeypatch):
    fake_tools(monkeypatch, work, timeout="checkpoint")
    assert not iq.infer(work, **PARAMS)
    for change in (dict(seed=84), dict(threads=1), dict(molecule="aa")):
        with pytest.raises(ValueError, match="settings"):
            iq.infer(work, **{**PARAMS, **change})
    fake_tools(monkeypatch, work, version="2.4.0")
    with pytest.raises(ValueError, match="version changed"):
        iq.infer(work, **PARAMS)
    calls = fake_tools(monkeypatch, work)
    for name, reason in [("input.fa", "Input"), ("aligned-codons.fasta", "alignment"),
                         ("ml.ckp.gz", "checkpoint")]:
        p = work / name
        saved = p.read_bytes()
        p.write_bytes(saved + b"\n")
        with pytest.raises(ValueError, match=reason):
            iq.infer(work, **PARAMS)
        p.write_bytes(saved)
    assert not calls


def test_foreign_job_and_bad_input_rejected(work, monkeypatch):
    calls = fake_tools(monkeypatch, work)
    assert not iq.infer(work, **dict(PARAMS, seconds=0))
    (work / "ml.ckp.gz").write_text("foreign")
    with pytest.raises(ValueError, match="manifest"):
        iq.infer(work, **PARAMS)
    with (work / "input.fa").open("a") as stream:
        stream.write(">D\nATGAAATAA\n")
    with pytest.raises(ValueError, match="unique"):
        iq.infer(work, **PARAMS)
    assert not calls


@pytest.mark.parametrize("bad", ["98", "101/100", "95/-1", "101.3/2", "99/0/0", ""])
def test_reject_bad_or_missing_support(work, bad):
    path = work / "ml.treefile"
    path.write_text(NEWICK.replace("92.5/98", bad))
    with pytest.raises(ValueError, match="support"):
        iq._check_tree(path, list("ABCD"))


def test_nonmatching_labels_and_invalid_lengths(work):
    path = work / "ml.treefile"
    path.write_text(NEWICK.replace("A:", "B:"))
    with pytest.raises(ValueError, match="tips"):
        iq._check_tree(path, list("ABCD"))
    path.write_text(NEWICK.replace("A:1", "A:-1"))
    with pytest.raises(ValueError, match="length"):
        iq._check_tree(path, list("ABCD"))
    path.write_text("(((A:0,E:0):0.000001,B:1)80/93:1,C:1,D:1);")
    iq._check_tree(path, list("ABCDE"))


def test_real_subprocess_interruption(tmp_path):
    with pytest.raises(subprocess.TimeoutExpired):
        iq._run([sys.executable, "-c", "import time; time.sleep(30)"], tmp_path, {},
                iq.time.monotonic() + 0.1)
