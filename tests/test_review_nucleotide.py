from copy import deepcopy

import pytest

from scanellome_db.candidate_state import sha
from scanellome_db.core import records
from scanellome_db.review_alignment import _nt_statistics, _project, comparisons
from test_review_alignment import GENUS, example


def test_same_references_and_complete_stored_query():
    bundle, item = example()
    before = deepcopy(bundle)
    view = comparisons(GENUS, bundle, [item])[item[0]]
    query, *peers = view["rows"]
    assert query["nt_aligned"].replace("-", "") == "ATGCTGGCTACGGCCTAACTGCCTAAGNNNT"
    assert query["aligned"].replace("-", "") == "MLATA*LPKX"
    assert view["tail"] == "T" and "nt_identity" not in query
    assert [row["acc"] for row in peers] == ["XY122000", "XY122002", "XY122003"]
    refs = {h.split(",")[0]: seq for h, seq in records(bundle["files"]["representatives.fasta"].decode())}
    for row in peers:
        assert row["nt_aligned"].replace("-", "") == refs[row["acc"]]
        assert len(row["nt_aligned"]) == len(query["nt_aligned"])
        assert row["nt_gaps"] == 1
        assert row["nt_identity"] == pytest.approx(100 * row["nt_matches"] / row["nt_compared"])
    assert bundle == before


def test_counts_ignore_ambiguity_gaps_and_shared_padding():
    stats = _nt_statistics("ACTGNNR-K--", "AGTGNTAAC-T")
    assert stats == dict(nt_matches=3, nt_compared=4, nt_gaps=2, nt_ambiguous=4, nt_identity=75.0)
    assert _nt_statistics("-NRT", "ACN-")["nt_identity"] is None
    assert _nt_statistics("TC", "GA")["nt_identity"] == 0.0
    rows = _project("ATGC", [("AT--GC", "ATTAGC"), ("AT-GC", "ATAGC")])
    for peer, gaps in zip(rows[1:], (2, 1)):
        assert _nt_statistics(rows[0], peer) == dict(
            nt_matches=4, nt_compared=4, nt_gaps=gaps, nt_ambiguous=0, nt_identity=100.0)


def test_nucleotide_pairs_keep_different_reference_lengths():
    bundle, item = example()
    files = bundle["files"]
    refs = {"XY122001": "ATGCTGGCTACGGCCTATCTGCCTAAGTAA",
            "XY122005": "ATGCTGGCTACGGCCGCTTATCTGCCTAAGTAA",
            "XY122006": "ATGCTGGCCTATCTGCCTAAGTAA"}
    files["representatives.fasta"] = "".join(
        f">{key},GENUS={GENUS},SPECIES={GENUS}_homin1\n{seq}\n" for key, seq in refs.items()).encode()
    bundle["state"]["representatives_sha256"] = sha(files["representatives.fasta"])
    view = comparisons(GENUS, bundle, [item])[item[0]]
    query, *peers = view["rows"]
    assert view["checked"] == 2
    assert {r["acc"] for r in peers} == set(refs) - {query["acc"]}
    for row in peers:
        assert row["nt_aligned"].replace("-", "") == refs[row["acc"]]
        pair = zip(query["nt_aligned"], row["nt_aligned"], strict=True)
        assert row["nt_compared"] + row["nt_ambiguous"] + row["nt_gaps"] == sum(
            a != "-" or b != "-" for a, b in pair)
