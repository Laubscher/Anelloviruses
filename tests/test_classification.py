from fractions import Fraction
import json
from pathlib import Path
from types import SimpleNamespace
import pytest
from scanellome_db.align import Comparator, prepare_sequence
from scanellome_db.classify import Classifier
from scanellome_db.core import classification_decision, partition, InvalidORF1
from scanellome_db.policy import CurationPolicy


def test_historical_samek_pairs():
    data = json.loads((Path(__file__).parent / "data/samek_protein.json").read_text())
    comp = Comparator(threads=2)
    try:
        for pair in data["pairs"]:
            score, matches, denominator = comp.compare(
                data["sequences"][pair["query"]], data["sequences"][pair["reference"]]
            )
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
