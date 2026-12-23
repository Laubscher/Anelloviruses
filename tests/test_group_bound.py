"""Compare the pruning bound with a standalone dynamic program on synthetic codons."""

from itertools import product
from random import Random
from types import SimpleNamespace

import pytest

from scanellome_db import align, group_bound as bound
from scanellome_db.codons import CODON_TABLE


SENSE = tuple(c for c, aa in CODON_TABLE.items() if aa != "*")
STOPS = ("TAA", "TAG", "TGA")


def oracle(a, b):
    def identical(x, y):
        return int(x[0] == y[0]) + int(x[1] == y[1]) + int(x[2] == y[2])

    right = [b[i:i+3] for i in range(0, len(b)-3, 3)]
    row = [0] * (len(right) + 1)
    for i in range(0, len(a)-3, 3):
        old, row = row, [0]
        for j, codon in enumerate(right, 1):
            row.append(max(old[j], row[-1], old[j-1] + identical(a[i:i+3], codon)))
    return row[-1] + identical(a[-3:], b[-3:])


def test_all_sense_codon_pairs_and_exhaustive_short_paths():
    pytest.importorskip("parasail")
    for a, b in product(SENSE, repeat=2):
        assert bound._upper_matches(a + "TAA", b + "TAG") == oracle(a + "TAA", b + "TAG")
    short = ["".join(body) + stop for n in range(1, 4)
             for body in product(("AAA", "CAG", "CGT"), repeat=n) for stop in STOPS]
    for a, b in product(short, repeat=2):
        assert bound._upper_matches(a, b) == oracle(a, b)


def test_legacy_bound_is_never_applied_to_direct_nucleotides():
    pytest.importorskip("parasail")
    random = Random(42)

    def sequence(n):
        return "".join(random.choices(SENSE, k=n)) + random.choice(STOPS)

    comparator = align.Comparator(cache_size=0)
    for n, m in product((1, 7, 8, 9, 15, 16, 17, 31, 32, 33, 65), repeat=2):
        a, b = sequence(n), sequence(m)
        upper = bound._upper_matches(a, b)
        assert upper == oracle(a, b) == bound._upper_matches(b, a)
        exact = comparator.compare(a, b)
        for minimum in (64, 69, 91, 100):
            assert not bound.can_skip(a, b, minimum)
            result = comparator.compare(a, b, minimum, outside_group=True)
            if result is None:
                assert exact[0] < minimum
            else:
                assert result == exact


@pytest.mark.parametrize("different, skip", [(92, False), (93, False), (94, True)])
def test_legacy_projection_boundary_is_inclusive(different, skip, monkeypatch):
    monkeypatch.setattr(bound, "METHOD", {"revision": "2026-10-21-protein1"})
    pytest.importorskip("parasail")
    reference = "ATG" + "CAA" * 98 + "TAA"
    query = "ATG" + "CAG" * different + "CAA" * (98 - different) + "TAA"
    assert bound._upper_matches(reference, query) == 300 - different
    assert bound.can_skip(reference, query, 69) is skip


@pytest.mark.parametrize("sequence", [
    "", "TAA", "TCTAG", "CCCCCC", "CCCTAACAGTAA", "CNGTAA", "CCCTAR", "ccctaa",
    "CCC" * 11000 + "TAA",
])
def test_unusable_sequences_never_prune(sequence):
    assert not bound.can_skip(sequence, "AAATAA", 69)
    assert not bound.can_skip("AAATAA", sequence, 69)


def test_unavailable_or_uncertain_bound_never_prunes(monkeypatch):
    def fail(*args):
        raise RuntimeError("native implementation unavailable")

    monkeypatch.setattr(bound, "_engine", fail)
    assert not bound.can_skip("CCCTAA", "AAATAG", 69)
    for result in (None, SimpleNamespace(score=0, saturated=True), SimpleNamespace(score=-1, saturated=False),
                   SimpleNamespace(score=4, saturated=False)):
        library = SimpleNamespace(nw_scan_16=lambda *args: result)
        monkeypatch.setattr(bound, "_engine", lambda: (library, None))
        assert not bound.can_skip("CCCTAA", "AAATAG", 69)


def test_case_insensitive_mapper_is_rejected(monkeypatch):
    parasail = pytest.importorskip("parasail")
    original = parasail.matrix_create
    monkeypatch.setattr(parasail, "matrix_create", lambda *args, **kwargs: original(*args, case_sensitive=False))
    bound._engine.cache_clear()
    try:
        assert bound._engine() is None
        assert not bound.can_skip("CCCTAA", "AAATAG", 69)
    finally:
        bound._engine.cache_clear()


def test_only_the_guided_other_groups_are_pruned_and_exact_scores_remain_available(monkeypatch):
    pytest.importorskip("parasail")
    from scanellome_db.classify import Classifier
    from scanellome_db.config import GENERA
    from scanellome_db.screening.group_guide import GroupGuide, _digest
    genus = GENERA["beta"]
    roots = ["db_" + genus + "-" + g for g in ("A", "B", "C", "NA")]
    a, b, c, na = roots
    query = "ATG" + "AAA" * 40 + "TAA"
    far = "ATG" + "CCC" * 40 + "TAA"
    near = "ATG" + "AAA" * 38 + "AACAACTAA"
    other = "ATG" + "GGG" * 40 + "TAA"
    refs = SimpleNamespace(genera=[genus], groups={genus: {a: [("A", "a", query)]}},
                           roots={genus: roots}, by_root={a: [("a", "a", query)], b: [("b", "b", far)],
                                                          c: [("c", "c", near)], na: [("d", "d", other)]},
                           species_genus=dict.fromkeys("abcd", genus))
    comp = align.Comparator(threads=2)
    try:
        classifier = Classifier(refs, comp, {})
        classifier.exhaustive_groups = True
        guide = classifier.group_guide = GroupGuide()
        guide.predictions[genus, "query"] = (_digest(query), tuple(roots[:3]), "patristic_distance", "test")
        hits, _ = classifier.within_genus("query", query, genus)
        assert set(hits) == {"a", "c"} and comp.group_skips == 1
        assert comp.compare(far, query)[0] > 0
        # A cached exact result takes precedence over a bound.
        assert next(comp.compare_other_groups([far], query, minimum=69)) is not None
        assert comp.group_skips == 1
        monkeypatch.setattr(bound, "can_skip", lambda *_: pytest.fail("stale guide used"))
        classifier.within_genus("query", query.replace("AAA", "AAG", 1), genus)
    finally:
        comp.close()
