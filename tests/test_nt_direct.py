"""Global nucleotide traceback, including platforms without the C++ extension."""
from concurrent.futures import ThreadPoolExecutor
import random

import pytest

from scanellome_db import nt_direct
from scanellome_db.representatives import make_aligner


def _expected(aligner, left, right):
    alignment = aligner.align(left, right)[0]
    return int(alignment.counts().identities), int(alignment.length)


def _cases():
    rng = random.Random(2278)
    for n in (1, 2, 3, 4, 5, 62, 63, 64, 125, 126, 127, 188, 189, 190, 1024, 4032):
        m = min(n + 7, 320)
        yield ("".join(rng.choices("ACGT", k=n)), "".join(rng.choices("ACGT", k=m)))
    yield "A" * 125 + "T", "G" + "A" * 127
    yield "AC" * 97, "CA" * 126
    yield "ATG" + "CTA" * 450 + "TAG", "ATG" + "CTA" * 340 + "CCT" * 10 + "TAG"


@pytest.mark.parametrize("use_extension", [False, True])
def test_direct_matches_first_biopython_trace_in_canonical_order(monkeypatch, use_extension):
    if use_extension and nt_direct.counts is None:
        pytest.skip("Optional nucleotide extension is unavailable")
    if not use_extension:
        monkeypatch.setattr(nt_direct, "counts", None)
    alg = make_aligner()
    for a, b in _cases():
        for x, y in ((a, b), (b, a)):
            if use_extension:
                assert nt_direct.counts(x, y) == _expected(alg, x, y)
            assert nt_direct.measure(x, y) == _expected(alg, *sorted((x, y)))


def test_nt_alignment_tie_has_a_fixed_orientation(monkeypatch):
    alg = make_aligner()
    # Both have optimal score -8, but gap placement changes the denominator.
    assert _expected(alg, "AACA", "CGAG") == (2, 6)
    assert _expected(alg, "CGAG", "AACA") == (1, 5)
    for backend in (nt_direct.counts, None):
        monkeypatch.setattr(nt_direct, "counts", backend)
        assert nt_direct.measure("AACA", "CGAG") == (2, 6)
        assert nt_direct.measure("CGAG", "AACA") == (2, 6)


def test_nt_unhandled_inputs_use_biopython(monkeypatch):
    alg = make_aligner()
    for a, b in (("RYSWKMBDHVN", "ACGTTGCAANN"), ("AGNT", "ACGT"),
                 ("N" * 10, "N" * 10), ("T" * 4033, "ACGT")):
        if nt_direct.counts is not None:
            assert nt_direct.counts(a, b) is None
            assert nt_direct.counts(b, a) is None
        expected = _expected(alg, *sorted((a, b)))
        assert nt_direct.measure(a, b) == nt_direct.measure(b, a) == expected
    monkeypatch.setattr(nt_direct, "counts", lambda *_: None)
    assert nt_direct.measure("AACA", "CGAG") == (2, 6)
    for a, b in (("", "A"), ("T", ""), ("", "")):
        with pytest.raises(ValueError, match="Empty nucleotide"):
            nt_direct.measure(a, b)


def test_direct_parallel_trace_buffers_are_isolated():
    alg = make_aligner()
    pairs = list(_cases())[:-1] + [("TNN", "ANN"), ("RYS", "ACG")]
    expected = [_expected(alg, *sorted(pair)) for pair in pairs]
    with ThreadPoolExecutor(max_workers=4) as pool:
        assert list(pool.map(nt_direct.measure, *zip(*(pairs * 4)))) == expected * 4
