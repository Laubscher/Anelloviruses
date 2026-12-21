"""Only complete public IQ-TREE pairs from the exact release may be rendered."""

from hashlib import sha256
import json

import pytest

from scanellome_db.core import records, write_fasta
from scanellome_db.visualization import dual_inference, dual_trees, trees
from scanellome_db.visualization.collect import read_genus
from scanellome_db.visualization.protein import translate_public
from test_group_check import mock_results
from test_public_tree import GENUS, REV, VERSION, partial


@pytest.fixture
def pair(repo, partial, tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail("A prepared release must not start inference")

    monkeypatch.setattr(dual_inference, "infer_pair", forbidden)
    monkeypatch.setattr(trees, "run_tree", forbidden)
    path = tmp_path / "pair"
    path.mkdir()
    data, _, _ = read_genus(repo.root, GENUS, VERSION)
    (path / "input.fa").write_bytes(data)
    rows = {key: translate_public(seq, key) for key, seq in records(data.decode())}
    a, b, c, d = rows
    mock_results(path, f"(({a}:1,{b}:1)94/98:1,{c}:1,{d}:1);",
                 f"(({b}:1,{d}:1)92/100:2,{a}:1,{c}:1);")
    (path / "input.fa").unlink()
    (path / "align.log").write_text("Strategy: FFT-NS-2")
    manifest = json.loads((path / "iq.json").read_text())
    manifest["translation"] = "public"
    for i, molecule in enumerate(("aa", "nt")):
        alignment = path / dual_inference.ALIGNMENTS[molecule]
        write_fasta(alignment, [(k, v[i]) for k, v in rows.items()])
        manifest["alignment_sha256"][molecule] = sha256(alignment.read_bytes()).hexdigest()
    (path / "iq.json").write_text(json.dumps(manifest))
    return path


def test_public_pair_uses_release_metadata_and_separate_branch_support(repo, pair, tmp_path):
    (pair / "metadata.json").write_text("irrelevant")
    output = tmp_path / "tree.json"
    trees.build(repo.root, GENUS, VERSION, REV, output, prepared_pair=pair)
    record = json.loads(output.read_text())
    assert record["json"]["meta"]["scanellome"]["lifecycle"] == "public"
    assert "preview" not in record and "fasttree" not in record
    assert record["revision"] == REV and record["r"] == 2 and record["n"] == 4
    aa = dual_trees.companion(record)
    assert "AA (LG+F+G4)" in aa["description"]
    assert "NT (GTR+F+G4)" in record["json"]["meta"]["description"]
    assert aa["newick"] == record["aa_newick"] != record["newick"]
    for root, expected in ((record["json"]["tree"], 98), (aa["tree"], 100)):
        support = {n["node_attrs"]["ufboot"]["value"] for n in dual_trees._nodes(root)
                   if "ufboot" in n["node_attrs"]}
        assert support == {expected}


@pytest.mark.parametrize("bad", ["different_input", "candidate_policy", "missing_aa", "wrong_row", "symlink"])
def test_public_pair_refuses_stale_or_partial_artifacts(repo, pair, tmp_path, bad):
    iq = pair / "iq.json"
    manifest = json.loads(iq.read_bytes())
    if bad == "different_input":
        manifest["input_sha256"] = "0" * 64
    elif bad == "candidate_policy":
        manifest["translation"] = "protein-x"
    elif bad == "missing_aa":
        (pair / "tree-aa.nwk").unlink()
    elif bad == "wrong_row":
        aa = pair / "aligned-aa.fasta"
        aa.write_bytes(aa.read_bytes().replace(b"\nM", b"\nL", 1))
        manifest["alignment_sha256"]["aa"] = sha256(aa.read_bytes()).hexdigest()
    else:
        (pair / "tree-aa.nwk").unlink()
        (pair / "tree-aa.nwk").symlink_to(pair / "tree.nwk")
    iq.write_text(json.dumps(manifest))
    output = tmp_path / "unavailable.json"
    with pytest.raises(ValueError):
        trees.build(repo.root, GENUS, VERSION, REV, output, prepared_pair=pair)
    assert not output.exists()
