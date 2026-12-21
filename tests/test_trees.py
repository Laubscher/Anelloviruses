"""Tree rooting, local comparison coverage and UI-7 coordinate checks."""

import base64
import gzip
import io
import json
from pathlib import Path
import re
import shutil
import subprocess

from Bio import Phylo
import pytest

from scanellome_db.visualization.comparisons import _order, _summarize
from scanellome_db.visualization.trees import build, oriented, trace


def encoded(rows):
    text = "".join(f">{key}\n{value}\n" for key, value in rows.items())
    return base64.b64encode(gzip.compress(text.encode())).decode()


def test_gap_in_other_tip_does_not_discard_locally_resolved_site():
    tree = {
        "name": "root",
        "children": [
            {"name": "inner", "children": [{"name": "a"}, {"name": "b"}]},
            {"name": "c"},
            {"name": "d"},
        ],
    }
    names, children, parents = _order(tree)
    gaps = {}
    sizes, result = _summarize(
        names,
        children,
        parents,
        encoded({"a": "-C", "b": "AA", "c": "AA", "d": "-A"}),
        "ACGT",
        gaps,
    )
    assert sizes == [2, 2]
    assert result[names.index("a")] == [[1, ["A2C"]], [1, ["A2C"]]]
    assert result[names.index("b")][0] == [2, []]
    assert gaps["a"] == [[[1, 1]]]


def test_ambiguous_internal_state_is_not_reported_as_a_mutation():
    tree = {"name": "root", "children": [{"name": "a"}, {"name": "b"}]}
    names, children, parents = _order(tree)
    sizes, result = _summarize(
        names, children, parents, encoded({"a": "A", "b": "C"}), "ACGT"
    )
    assert sizes == [1, 1]
    assert result[1:] == [[[0, []], [0, []]], [[0, []], [0, []]]]


@pytest.mark.parametrize("newick", ["(a:0);", "(a:0,b:0,c:0);", "((a:1,b:1):1,c:2);"])
def test_rooting_preserves_leaf_distances(newick):
    tree = Phylo.read(io.StringIO(newick), "newick")
    graph, root = oriented(tree)
    tips = tree.get_terminals()
    for start in tips:
        stack = [(start, None, 0)]
        distances = {}
        while stack:
            node, previous, distance = stack.pop()
            distances[node] = distance
            stack.extend(
                (n, node, distance + length)
                for n, length in graph[node].items()
                if n != previous
            )
        for end in tips:
            assert distances[end] == pytest.approx(tree.distance(start, end))
    assert trace(graph, root)[1]


def test_ui7_ungapped_coordinates():
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    path = Path(__file__).parents[1] / "scanellome_db/visualization/ui.html"
    code = re.search(
        r"function sequenceCalls\(.*?(?=\nfunction scanCount)", path.read_text(), re.S
    )[0]
    code += '\nconsole.log(JSON.stringify(sequenceCalls(["A3C","T8G","A10C"],[[1,2],[5,6]])));'
    result = subprocess.check_output(["node", "-e", code], text=True)
    assert json.loads(result) == [["A3C", "A1C"], ["T8G", "T4G"], ["A10C", "A6C"]]


def test_single_accession_tree_is_explicitly_unavailable(repo, tmp_path, monkeypatch):
    from scanellome_db.visualization import dual_inference

    def unexpected(*args, **kwargs):
        pytest.fail("No inference should run with fewer than four accessions")

    monkeypatch.setattr(dual_inference, "infer_pair", unexpected)
    output = tmp_path / "tree.json"
    with pytest.raises(ValueError, match="at least four eligible accessions"):
        build(repo.root, "Zetatorquevirus", "2025.3", "a" * 40, output, threads=1)
    assert not output.exists()
