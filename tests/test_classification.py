from fractions import Fraction
import json
from pathlib import Path
from types import SimpleNamespace
import pytest
from scanellome_db.align import Comparator, prepare_sequence, projected_matches
from scanellome_db.classify import Classifier
from scanellome_db.core import classification_decision, partition, InvalidORF1
from scanellome_db.policy import CurationPolicy


def test_historical_samek_projections_still_reproduce_old_evidence():
    pytest.importorskip("parasail")
    data = json.loads((Path(__file__).parent / "data/samek_protein.json").read_text())
    comp = Comparator(threads=2)
    try:
        for pair in data["pairs"]:
            first, second = (prepare_sequence(seq) for seq in sorted(
                data["sequences"][pair[k]] for k in ("query", "reference")))
            matches = projected_matches(comp.protein_trace(first, second), first, second)
            denominator = max(len(first.nucleotides), len(second.nucleotides))
            score = Fraction(100 * matches, denominator)
            assert (matches, denominator) == (pair["matches"], pair["max_raw_length"])
            assert (score > 69) == (
                int(pair["species"]) == (17 if pair["query"] == "PV860034" else 16)
            )
    finally:
        comp.close()


@pytest.mark.parametrize(
    "score,accepted",
    [
        (Fraction(69), False),
        (Fraction(690001, 10000), True),
        (Fraction(695, 10), True),
        (Fraction(70), True),
    ],
)
def test_strict_threshold_without_integer_truncation(score, accepted):
    species, decision, _ = classification_decision(
        {"s": (score, "ref", 0, 0)}, {"s": True}
    )
    assert (species == "s") == accepted


def test_official_or_candidate_overlaps_are_proposals():
    hits = {"a": (80, "r1", 80, 100), "b": (75, "r2", 75, 100)}
    assert classification_decision(hits, {"a": True, "b": True})[:2] == (
        "a",
        "best_ictv_identity_review",
    )
    assert classification_decision(hits, {"a": True, "b": False}) == (
        "a",
        "proposed_merge_into_ictv",
        ["b"],
    )
    assert classification_decision(hits, {"a": False, "b": False}) == (
        "a",
        "proposed_candidate_merge",
        ["b"],
    )


def test_synonymous_codons_and_stops_are_counted_in_nucleotides():
    comp = Comparator()
    try:
        assert comp.compare("ATGGAATAA", "ATGGAGTAG") == (Fraction(700, 9), 7, 9)
        a, b = (
            "ATG" + "GCTTTC" * 8 + "TAA",
            "ATG" + "GCTTTC" * 4 + "TGGTGG" + "GCTTTC" * 4 + "TAG",
        )
        score, matches, denom = comp.compare(a, b)
        assert matches == len(a) - 1 and denom == len(b)
    finally:
        comp.close()


def test_ambiguous_stop_cannot_pass_identity_shortcut():
    comp = Comparator()
    try:
        with pytest.raises(InvalidORF1):
            comp.compare("ATGTARTAA", "ATGTARTAA")
        assert prepare_sequence("ATGGCNTTYAANTAA").protein == "MAFX"
    finally:
        comp.close()


def test_filters_exact_boundary_and_possible_stops():
    policy = CurationPolicy()
    assert policy.quality("ATG" + "GCN" * 3 + "GCC" * 595 + "TAA") == []
    assert "ambiguity_over_0.5pct" in policy.quality(
        "ATG" + "GCN" * 10 + "GCC" * 588 + "TAA"
    )
    assert "possible_internal_stop" in policy.quality(
        "ATG" + "TAN" + "GCC" * 597 + "TAA"
    )
    assert any(
        r.startswith("invalid_orf1")
        for r in policy.quality("ATG" + "TAR" + "GCC" * 597 + "TAA")
    )


def test_existing_record_does_not_depend_on_acc_csv():
    rows = partition(["AC123456.2"], {"AC123456"}, {"AC123456"}, set(), set())
    assert rows["present_here"] == ["AC123456.2"] and not rows["new"]


def test_fallback_and_retry_only_compare_added_references():
    refs = SimpleNamespace(
        genera=["A", "B"],
        roots={"A": ["a1", "a2"], "B": ["b"]},
        groups={"A": {"a1": [("group", "gp", "group")]}},
        by_root={
            "a1": [("s1", "r1", "first")],
            "a2": [("s2", "r2", "second")],
            "b": [("s3", "r3", "third")],
        },
        species_genus={"s1": "A", "s2": "A", "s3": "B"},
    )

    class Compare:
        def __init__(self):
            self.seen = []

        def compare_many(self, sequences, query, minimum=0):
            for seq in sequences:
                self.seen.append(seq)
                yield (65 if seq == "group" else 80 if seq == "new" else 50, 0, 100)

    compare = Compare()
    classifier = Classifier(refs, compare, {})
    assert classifier.decide("q", "query", "A")[2] == "no_hit"
    assert compare.seen == ["group", "first", "second", "third"]
    refs.by_root["a2"].append(("s2", "r4", "new"))
    assert classifier.decide("q", "query", "A")[1] == "s2"
    assert compare.seen == ["group", "first", "second", "third", "new"]

def test_samek_direct_identity_uses_all_columns_and_reveals_competing_hits():
    from scanellome_db.representatives import identity, make_aligner

    data = json.loads((Path(__file__).parent / "data/samek_protein.json").read_text())
    direct = Comparator()
    oracle = make_aligner()
    scores = {}
    for pair in data["pairs"]:
        x, y = sorted(data["sequences"][pair[k]] for k in ("query", "reference"))
        aln = oracle.align(x, y)[0]
        score, matches, columns = direct.compare(y, x)
        assert (matches, columns) == (round(identity(aln) * aln.length), aln.length)
        assert columns >= max(len(x), len(y))
        assert score == Fraction(100 * matches, columns)
        assert direct.compare(x, y) == (score, matches, columns)
        scores.setdefault(pair["query"], {})[int(pair["species"])] = score
    for query, hits in scores.items():
        assert all(score > 69 for score in hits.values())
        assert max(hits, key=hits.get) == (17 if query == "PV860034" else 16)


def test_direct_indels_are_not_constrained_to_codons(monkeypatch):
    def no_projection(*args):
        pytest.fail("Direct comparison should not request a protein trace")

    monkeypatch.setattr(Comparator, "protein_trace", no_projection)
    x, y = "ATGCAAGGGTAA", "ATGACAGGGTAA"
    direct = Comparator()
    expected = Fraction(1100, 13), 11, 13
    assert direct.compare(x, y) == expected
    assert direct.compare(y, x) == expected
    assert direct.calls == direct.cache_hits == 1


@pytest.mark.parametrize("groups,hit,na_hit,expected", [
    ({"a": 64}, 70, 50, ["a", "root-NA"]),
    ({"a": 64}, 69, 50, ["a", "root-NA", "b"]),
    ({"a": 64}, 50, 75, ["a", "root-NA", "b"]),
    ({"a": 64}, 75, 75, ["a", "root-NA", "b"]),
    ({"a": 63}, 70, 50, ["a", "b", "root-NA"]),
    ({"a": 65, "b": 66}, 72, 50, ["a", "b", "root-NA"]),
    ({"root-NA": 73}, 70, 50, ["a", "b", "root-NA"]),
])
def test_only_narrow_confirmed_groups_and_keep_unassigned_refs(groups, hit, na_hit, expected):
    roots = ["a", "b", "root-NA"]
    refs = SimpleNamespace(
        roots={"G": roots},
        groups={"G": {g: [(g, g, g)] for g in groups}},
        by_root={g: [(g, g, g)] for g in roots},
    )

    class Compare:
        def compare_many(self, sequences, query, minimum):
            values = groups if minimum == 64 else {"a": hit, "b": 80, "root-NA": na_hit}
            return ((values[s], values[s], 100) for s in sequences)

    classifier = Classifier(refs, Compare(), {})
    classifier.within_genus("q", "query", "G")
    assert list(classifier.scan_cache["q"]) == expected
