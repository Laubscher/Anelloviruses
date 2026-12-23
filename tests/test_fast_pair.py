"""Candidate FastTree jobs share one alignment and keep native support labels."""

import hashlib
import json
from pathlib import Path
import shutil

import pytest

from scanellome_db import dual_jobs
from scanellome_db.visualization import fast_pair
from scanellome_db.visualization.dual_trees import validate_pair


def sha(raw):
    return hashlib.sha256(raw.encode()).hexdigest()


NT = "((A:0.1,B:0.2)0.97:0.01,C:0.05,D:0.1);"
AA = "((A:0.0,C:0.0):0.3,B:0.4,D:0.3);"
META = dict(engine="FastTree", version="2.1.11", models={"nt": "GTR+CAT", "aa": "LG+CAT"},
            translation="protein-x", mafft="v7.525", input_sha256="a" * 64,
            alignment_sha256={"nt": "b" * 64, "aa": "c" * 64},
            tree_sha256={"nt": sha(NT), "aa": sha(AA)})


def test_candidate_settings_and_duplicate_tips():
    validate_pair(META, NT, AA, "ABCD")
    with pytest.raises(ValueError, match="publication"):
        validate_pair(dict(META, translation="public"), NT, AA, "ABCD", public=True)
    for change in ({"ufboot": 1000}, {"sh_alrt": 1000}, {"models": {"nt": "GTR+CAT", "aa": "JTT+CAT"}},
                   {"engine": "Unknown"}, {"engine": "IQ-TREE"}):
        with pytest.raises(ValueError):
            validate_pair(dict(META, **change), NT, AA, "ABCD")


@pytest.mark.parametrize("bad", [
    NT.replace("0.97", value) for value in ("1.5", "85/92", "", "-0.001")
] + [NT.replace("B:", "A:"), NT.replace("0.2", "-0.2")])
def test_self_consistent_hash_does_not_bypass_tree_validation(bad):
    manifest = dict(META, tree_sha256={"nt": sha(bad), "aa": sha(AA)})
    with pytest.raises(ValueError):
        validate_pair(manifest, bad, AA, "ABCD")


@pytest.mark.skipif(not (shutil.which("mafft") and (shutil.which("fasttree") or shutil.which("FastTree"))),
                    reason="MAFFT and FastTree required")
def test_fasttree_cli_and_cache(tmp_path, monkeypatch):
    work = tmp_path / "job"
    work.mkdir()
    cache = tmp_path / "cache"
    monkeypatch.setenv("SCANELLOME_IQ_CACHE", str(cache))
    monkeypatch.delenv("SCANELLOME_IQ_DEADLINE", raising=False)
    sequences = ["GCTTACCGTGAC", "ATTTACCGTGAC", "GCTAGTAAAGAC", "GAATACCGTTTT"]
    fasta = "".join(f">{k}\nATG{seq * 10}TAA\n" for k, seq in zip("ABCD", sequences))
    (work / "input.fa").write_text(fasta)
    (work / "unit.json").write_text(json.dumps({"digest": sha(fasta)}))
    monkeypatch.setenv("GH_TOKEN", "must-not-be-inherited")
    calls = []
    original = fast_pair.shared.engine._run

    def logged(argv, cwd, env, deadline, **kw):
        assert "GH_TOKEN" not in env
        assert "iqtree" not in Path(argv[0]).name.lower()
        if "-out" in argv:
            calls.append(argv[1:argv.index("-out")])
        return original(argv, cwd, env, deadline, **kw)

    monkeypatch.setattr(fast_pair.shared.engine, "_run", logged)
    args = ["fasttree", "--work", str(work), "--threads", "1", "--out"]
    for attempt in ("first", "second"):
        output = tmp_path / attempt
        assert dual_jobs.main([*args, str(output)]) == 0
        meta = json.loads((output / "iq.json").read_bytes())
        assert meta["engine"] == "FastTree" and meta["input_sha256"] == sha(fasta)
        validate_pair(meta, (output / "tree.nwk").read_text(), (output / "tree-aa.nwk").read_text(), "ABCD")
        assert calls == [["-nt", "-gtr"], ["-lg"]]
    next((cache / "fasttree").glob("*/tree-aa.nwk")).write_text(AA)
    with pytest.raises(ValueError, match="Cached FastTree pair changed"):
        dual_jobs.main([*args, str(tmp_path / "corrupt")])
    assert not (tmp_path / "corrupt").exists()
