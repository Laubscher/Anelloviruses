"""Synthetic, local classification metadata. No sequence data or external lookups."""

from hashlib import sha256
import json

import pytest

from scanellome_db import mirror_catalog, mirror_tree

pytest.importorskip("Bio.Phylo")


@pytest.fixture(autouse=True)
def catalogue(monkeypatch):
    exemplars = {"A1": ("Firstvirus", "Firstvirus one"), "A2": ("Firstvirus", "Firstvirus two"),
                 "B1": ("Secondvirus", "Secondvirus one"), "B2": ("Secondvirus", "Secondvirus two")}
    monkeypatch.setattr(mirror_catalog, "exemplars", lambda: exemplars)


def run(tmp_path, text, keys=("Q1.1",)):
    path = tmp_path / "classification.nwk"
    path.write_text(text, encoding="ascii")
    result = mirror_tree.placements(path, set(keys))
    assert path.read_text() == text
    return result


def test_closest_qualifying_clade_and_no_self(tmp_path):
    text = "[&R] (((Q1.1:0.9,A1.2:1):0.2,A2:9)89/98:0.3,(B1,B2,Q2.3),Q3.1);"
    hits, summary = run(tmp_path, text, ["Q1.1", "Q2.3", "Q3.1", "A1.2", "X1.1", "A2.1", "Q1.2"])
    assert hits == {
        "Q1.1": ("Firstvirus", "concordant_clade"),
        "Q2.3": ("Secondvirus", "concordant_clade"),
        "Q3.1": ("", "mixed_clade"),
        "A1.2": ("", "ictv_exemplar"),
    }
    assert summary["tree_sha256"] == sha256(text.encode()).hexdigest()
    assert summary["ictv_version"] == mirror_catalog.VERSION
    assert summary["queries"] == 7 and summary["present"] == 4
    assert summary["version_mismatches"] == 2 and summary["missing"] == 3
    assert summary["suggested"] == 2 and summary["abstained"] == 2
    assert summary["reference_genera"] == 2 and summary["exemplars"] == 4
    assert summary["reasons"] == {"concordant_clade": 2, "ictv_exemplar": 1, "mixed_clade": 1}
    assert json.loads(json.dumps(summary)) == summary


@pytest.mark.parametrize(("tree", "reason"), [
    ("(Q1.1,Q2.1);", "no_exemplars"),
    ("((Q1.1,A1),B1);", "single_exemplar"),
    ("(Q1.1,A1,A2);", "no_competing_genus"),
    ("((A1,Q1.1,A2):0,B1);", "mixed_clade"),
    ("(A1,Q1.1,A2,B1);", "mixed_clade"),
    ("((Q1.1,A1,B1),A2);", "mixed_clade"),
    ("((Q1.1,A1:0.001,B1:100),A2,B2);", "mixed_clade"),
])
def test_abstain_when_topology_is_insufficient(tmp_path, tree, reason):
    hits, summary = run(tmp_path, tree)
    assert hits == {"Q1.1": ("", reason)}
    assert summary["suggested"] == 0


@pytest.mark.parametrize("text", [
    "(Q1,A1,B1);", "(Q1.0,A1,B1);", "(Q1.01,A1,B1);",
    "(Q1.1,A1,A1.1,B1);", "(Q1.1,A1.1,A1.2,B1);", "(Q1.1,Q1.2,A1,B1);",
    "(Q1.1,Q1.1,A1,B1);", "((Q1.1),A1,B1);", "(Q1.1,A1,B1)", "(Q1.1,A1,B1);(A2,B2);",
    "(Q1.1:1e400,A1,B1);", "(Q1.1:-1,A1,B1);", "(Q1.1:1:2,A1,B1);",
    "(Q1.1 Q2.1,A1,B1);", "(Q1.1,A1,B1;", "[&U] (Q1.1,A1,B1);",
])
def test_bad_labels_or_structure_fail_closed(tmp_path, text):
    with pytest.raises(ValueError):
        run(tmp_path, text)


def test_require_exact_version_for_every_query(tmp_path):
    with pytest.raises(ValueError, match="accession.version"):
        run(tmp_path, "((Q1.1,A1,A2),B1);", {"Q1"})


def test_refuse_symlink_tree(tmp_path):
    tree = tmp_path / "real.nwk"
    tree.write_text("((Q1.1,A1,A2),B1);")
    alias = tmp_path / "link.nwk"
    alias.symlink_to(tree)
    with pytest.raises(ValueError, match="local Newick"):
        mirror_tree.placements(alias, {"Q1.1"})
