"""Offline prototypes only. These tests use synthetic, local input."""
from contextlib import closing
from hashlib import sha256
from pathlib import Path
import sqlite3
import subprocess
import sys
from types import SimpleNamespace

import pytest

from scanellome_db import align
from scanellome_db.classify import Classifier
from scanellome_db.screening.identity import IdentityMatrix
from scanellome_db.screening.phylogeny import GroupOrder, NucleotideGuide
from scanellome_db.visualization.collect import canonical_fasta


def test_active_pipeline_does_not_load_experiments(tmp_path):
    subprocess.run(
        [sys.executable, "-B", "-c", """
import sys
sys.path.insert(0, sys.argv[1])
from scanellome_db import cli, classify, pipeline, align
assert not any(name.startswith("scanellome_db.screening") for name in sys.modules)
""", str(Path(__file__).resolve().parents[1])],
        cwd=tmp_path,
        check=True,
    )
    assert not list(tmp_path.iterdir())


@pytest.fixture
def direct():
    pytest.importorskip("parasail")
    engine = align.Comparator(cache_size=0)
    try:
        yield engine
    finally:
        engine.close()


def _orf(differences=0):
    # Synonymous changes give exact identities on both sides of the 69% boundary.
    return "ATG" + "CAG" * differences + "CAA" * (98 - differences) + "TAA"


def test_matrix_reuse_symmetry_and_content_invalidation(direct, tmp_path, monkeypatch):
    path = tmp_path / "matrix.db"
    a, b, c = _orf(), _orf(92), _orf(93)
    expected = direct.compare(a, b)
    with IdentityMatrix(path) as first:
        assert first.compare(a, b) == expected
        assert first.compare(b, a) == expected
        assert first.hits == first.misses == 1
    with IdentityMatrix(path) as second:
        assert second.compare(b, a) == expected
        assert second.hits == 1 and second.misses == 0
        assert second.compare(a, c) == direct.compare(a, c)
        assert second.misses == 1
    monkeypatch.setitem(align.METHOD, "revision", "test-new-revision")
    with IdentityMatrix(path) as updated:
        assert updated.compare(b, a) == expected
        assert updated.misses == 1 and updated.hits == 0
    with closing(sqlite3.connect(path)) as db:
        assert db.execute("SELECT count(*) FROM identity_v1").fetchone() == (3,)


def test_changed_method_rolls_back_incomplete_session(direct, tmp_path, monkeypatch):
    path = tmp_path / "matrix.db"
    with pytest.raises(RuntimeError, match="Alignment method changed"):
        with IdentityMatrix(path) as matrix:
            matrix.compare(_orf(), _orf(2))
            monkeypatch.setitem(align.METHOD, "algorithm", "changed during test")
            matrix.compare(_orf(), _orf(2))
    with closing(sqlite3.connect(path)) as db:
        assert db.execute("SELECT count(*) FROM identity_v1").fetchone() == (0,)


def test_inconsistent_cached_counts_do_not_produce_a_score(direct, tmp_path):
    path = tmp_path / "matrix.db"
    with IdentityMatrix(path) as matrix:
        matrix.compare(_orf(), _orf(2))
    with closing(sqlite3.connect(path)) as db, db:
        db.execute("UPDATE identity_v1 SET denominator=1")
    with IdentityMatrix(path) as matrix, pytest.raises(ValueError, match="Invalid cached"):
        matrix.compare(_orf(), _orf(2))


def test_length_skip_is_never_a_score_even_after_measurement(direct, tmp_path):
    a, b = _orf(), "ATGCAATAA"
    with IdentityMatrix(tmp_path / "cache.db") as matrix:
        assert matrix.compare(a, b, minimum=69) is None
        assert not matrix.misses
        assert matrix.compare(b, a) == direct.compare(b, a)
        assert matrix.compare(a, b, minimum=64) is None
        assert matrix.compare(a, b) == direct.compare(a, b)
        assert (matrix.hits, matrix.misses, matrix.skips) == (1, 1, 2)
        with pytest.raises(ValueError, match="Missing terminal stop"):
            matrix.compare(a, "ATGCAACAA", minimum=69)


def test_sparse_and_direct_decisions_are_equal_at_cutoff(direct, tmp_path):
    refs = SimpleNamespace(
        groups={}, roots={"G": ["root"]}, genera=["G"],
        by_root={"root": [("S", "r", _orf())]}, species_genus={"S": "G"},
    )
    baseline = Classifier(refs, direct, {"S": True})
    with IdentityMatrix(tmp_path / "matrix.db") as matrix:
        for count, decision in [(94, "no_hit"), (93, "exactly_69"), (92, "single_species")]:
            args = (str(count), _orf(count), "G")
            expected = baseline.decide(*args)
            assert expected[2] == decision
            for _ in range(2):
                assert Classifier(refs, matrix, {"S": True}).decide(*args) == expected
        assert matrix.hits == 3


SEQUENCES = {key: _orf(i) for i, key in enumerate(("q", "a", "b", "b2", "c"))}
GROUPS = ("A", "C", "B")
REFERENCES = {"a": "A", "b": "B", "c": "C", "b2": "B"}


def _tree(text="((q:1,b:1)90/95:3,(a:2,c:1,b2:8)90/95:6);"):
    return dict(
        molecule="nt", newick=text, tree_sha256=sha256(text.encode()).hexdigest(),
        input_sha256=sha256(canonical_fasta(SEQUENCES)).hexdigest(),
    )


def test_patristic_order_retains_every_group_and_ignores_self():
    pytest.importorskip("Bio.Phylo")
    guide = NucleotideGuide(_tree(), SEQUENCES)
    order = guide.order("q", GROUPS, {**REFERENCES, "q": "A"})
    assert order == GroupOrder(("B", "C", "A"), "patristic_distance")
    assert guide.order("novel", GROUPS, REFERENCES) == GroupOrder(GROUPS, "unplaced_query")
    assert guide.order("q", GROUPS, {"a": "A"}) == GroupOrder(GROUPS, "missing_group")
    assert guide.order("q", GROUPS, {**REFERENCES, "z": "B"}) == GroupOrder(GROUPS, "missing_reference")


@pytest.mark.parametrize("result, source, reason", [
    (None, SEQUENCES, "missing_tree"),
    (_tree() | {"molecule": "aa"}, SEQUENCES, "not_nucleotide"),
    (_tree() | {"newick": "(q:1,b:1);"}, SEQUENCES, "stale_tree"),
    (_tree(), SEQUENCES | {"q": _orf(5)}, "stale_tree"),
    (_tree(), SEQUENCES | {"q": "MEPQP*"}, "invalid_input"),
    (_tree("(q:1,b:1,a:2,b2:2,c:1);"), SEQUENCES, "tied_groups"),
    (_tree("(q:1,b:1,a:2,b2:2,c);"), SEQUENCES, "invalid_tree"),
    (_tree("(q:1,b:-1,a:2,b2:2,c:1);"), SEQUENCES, "invalid_tree"),
    (_tree("(q:1,b:1,a:2,b2:2,b:1);"), SEQUENCES, "invalid_tree"),
    (_tree("(q:1,b:1,a:2,b2:2);"), SEQUENCES, "invalid_tree"),
    (_tree("(q:1,b:1,a:2,b2:2,c:1;"), SEQUENCES, "invalid_tree"),
])
def test_uncertain_guides_preserve_exhaustive_order(result, source, reason):
    pytest.importorskip("Bio.Phylo")
    assert NucleotideGuide(result, source).order("q", GROUPS, REFERENCES) == GroupOrder(GROUPS, reason)
