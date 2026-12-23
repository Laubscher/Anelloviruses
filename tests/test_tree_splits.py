from copy import deepcopy
from io import StringIO

import pytest
from Bio import Phylo

from scanellome_db.tree_splits import annotate
from scanellome_db.visualization.trees import tree_record


def results(tree, labels, display=None):
    return {row["group"]: row for row in annotate(tree, labels, display)}


def test_unrooted_group_and_its_complement_share_support_including_zero():
    labels = dict(A="F", B="F", C="G", D="G")
    rows = results("(A,B,(C,D)0/99);", labels)
    for name in ("F", "G"):
        assert rows[name] == dict(group=name, tips=2, monophyletic=True, sh_alrt=0.0,
                                  ufboot=99.0, conflicting_sh_alrt=None, conflicting_ufboot=None)
    assert results("((A,B)0/99,(C,D));", labels) == rows
    assert results("(D,(B,A)0/99,C);", dict(reversed(list(labels.items())))) == rows


def test_fasttree_support_follows_splits_after_rerooting_and_keeps_zero():
    labels = dict(A="F", B="F", C="G", D="G")
    display = {"children": [{"name": "A"}, {"name": "B"},
                           {"children": [{"name": "C"}, {"name": "D"}],
                            "node_attrs": {"ufboot": {"value": 95}}}]}
    rows = annotate("((A,B)0.0,C,D);", labels, display, fasttree=True)
    assert len(rows) == 2 and all(row["sh_like"] == 0 for row in rows)
    assert display["children"][2]["node_attrs"] == {"sh_like": {"value": 0}}
    conflicts = annotate("((A,C)0.99,B,D);", labels, fasttree=True)
    assert all(row["sh_like"] is None and row["conflicting_sh_like"] == 0.99 for row in conflicts)
    for invalid in ("98/99", "1.01", "-0.1", "NaN"):
        with pytest.raises(ValueError):
            annotate(f"((A,B){invalid},C,D);", labels, fasttree=True)


def test_incompatible_splits_rank_by_bootstrap_then_sh_and_ignore_nested_edges():
    tree = "(((A,B)100/100,C)99/50,(D,E)74.3/96,(F,G)73/96,H);"
    labels = {name: "F" if name in "ABDF" else "NA" for name in "ABCDEFGH"}
    row, = annotate(tree, labels)
    assert row == dict(group="F", tips=4, monophyletic=False, sh_alrt=None, ufboot=None,
                       conflicting_sh_alrt=74.3, conflicting_ufboot=96.0)


def test_missing_support_is_not_missing_topology():
    labels = dict(A="F", B="F", C="NA", D="n/a")
    direct, = annotate("((A,B),C,D);", labels)
    assert direct["monophyletic"] is True and direct["ufboot"] is None
    conflict, = annotate("((A,C),B,D);", labels)
    assert conflict["monophyletic"] is False and conflict["conflicting_ufboot"] is None
    unresolved, = annotate("(A,C,B,D);", labels)
    assert unresolved["monophyletic"] is None


def test_uninformative_groups_remain_undetermined():
    tree = "((A,B)87/94,C,D);"
    for names in ["FFFF", "FFFG", "AAAN"]:
        assert all(row["monophyletic"] is None for row in annotate(tree, dict(zip("ABCD", names))))
    assert annotate(tree, dict.fromkeys("ABCD", "NA")) == []


def test_original_support_retained_when_midpoint_splits_an_internal_edge():
    tree = "((A:1,B:1)90/82:1,C:1,(D:1,E:1)74/95:10);"
    labels = dict(A="F", B="F", C="NA", D="G", E="G")
    info = {k: dict(group=g, species="sp", representative=False) for k, g in labels.items()}
    counts = dict(n=5, r=0, sp=1, groups={"F": 2, "G": 2, "NA": 1})
    display, _ = tree_record(Phylo.read(StringIO(tree), "newick"), info, counts, "example")
    display["node_attrs"]["ufboot"] = {"value": -1}
    annotate(tree, labels, display)
    assert "ufboot" not in display["node_attrs"]
    assert len(display["children"]) == 2
    for child in display["children"]:
        assert child["node_attrs"]["sh_alrt"] == {"value": 74}
        assert child["node_attrs"]["ufboot"] == {"value": 95}
        if len(child["children"]) == 2 and any("children" in c for c in child["children"]):
            ab, = [c for c in child["children"] if "children" in c]
            assert ab["node_attrs"]["ufboot"] == {"value": 82}
            assert ab["node_attrs"]["sh_alrt"] == {"value": 90}
            assert ab["node_attrs"]["group"] == {"value": "F"}
            assert all("ufboot" not in n["node_attrs"] for n in ab["children"])


@pytest.mark.parametrize("bad", [
    "", "((A,B),C,D)", "((A,B),C,D;", "((A,B),C,D);(A,B);",
    "((A,A),C,D);", "(A,B,C);", "((A,B),C,E);", "((A,B),C,);",
    "((A,B)90/101,C,D);", "((A,B)99,C,D);", "((A,B)-1/90,C,D);",
    "((A,B)NaN/5,C,D);", "((A,B)90/90/90,C,D);", "((A,B):1e999,C,D);",
    "((A,B)99/99,(C,D)99/90);", "((A,B):1,C:-1,D);", "(((A,B)),C,D);",
])
def test_bad_newick_or_labels_fail_closed(bad):
    with pytest.raises(ValueError):
        annotate(bad, dict(A="A", B="A", C="B", D="B"))


@pytest.mark.parametrize("bad", [[], None, {}, {"A": None}, {"": "F"}, {"A": " "}])
def test_bad_label_map(bad):
    with pytest.raises(ValueError):
        annotate("A;", bad)


@pytest.mark.parametrize("display", [
    {"children": ["A", "B"]},
    {"children": "A"},
    {"children": [{"name": x} for x in "AABC"]},
    {"children": [{"name": x} for x in "ABC"]},
    {"children": [{"name": x} for x in "ABCD"]},
    {"children": [{"children": [{"name": "A"}, {"name": "C"}]}, {"name": "B"}, {"name": "D"}]},
    {"children": [{"name": "A", "node_attrs": []}]},
])
def test_mismatched_display_is_not_partially_annotated(display):
    before = deepcopy(display)
    with pytest.raises(ValueError):
        annotate("((A,B)98/99,C,D);", dict(A="F", B="F", C="G", D="G"), display)
    assert display == before


def test_deep_tree_does_not_depend_on_python_recursion():
    tips = ["t" + str(i) for i in range(1500)]
    tree = "(" * (len(tips) - 2) + ",".join(tips[:2])
    tree += "".join(")95/81," + key for key in tips[2:-1]) + "," + tips[-1] + ");"
    row, = annotate(tree, {k: "F" if k in tips[:2] else "NA" for k in tips})
    assert row["monophyletic"] and row["ufboot"] == 81
