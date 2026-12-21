import pytest

from scanellome_db.core import (
    InvalidORF1, extract_orfs, validate_extraction, validate_orf1,
)
from scanellome_db.orf import _short_orfs, read_batch


def _complete(length):
    return "ATG" + "CAA" * (length // 3 - 2) + "TAA"


def _reverse(dna):
    return dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]


@pytest.mark.parametrize("offset", [0, 1, 2])
@pytest.mark.parametrize("reverse", [False, True])
def test_short_all_six_frames(offset, reverse):
    seq = "ACG" + "CAA" * 519 + "TAG"
    dna = "C" * offset + seq + "C" * 3
    assert list(_short_orfs(_reverse(dna) if reverse else dna)) == [seq]


def test_short_orfs_use_first_start_and_respect_stops():
    long = "ATG" + "CAA" * 99 + _complete(1500)
    assert list(_short_orfs(long)) == []
    assert list(_short_orfs("ATGTAG" + _complete(1500))) == [_complete(1500)]
    assert list(_short_orfs(_complete(1563)[:-3])) == []


def test_mixed_batch_and_replay(repo, tmp_path):
    rows = [
        ("AB000001.1", _complete(1497)),
        ("AB000002.3", _complete(1500)),
        ("AB000003", _reverse("CC" + _complete(1563) + "CCC")),
        ("AB000004", _complete(1797)),
        ("AB000005", _complete(1800)),
        ("AB000006", _complete(1797)),
        ("AB000007", _complete(1500)),
        ("AB000008", _complete(1800) + _complete(1563)),
    ]
    ids = {f"Q{i:08d}": h.split(".")[0] for i, (h, _) in enumerate(rows, 1)}
    minima = {f"AB{i:06d}": 1500 for i in (1, 2, 3, 4, 8)}
    minima["AB000006"] = 1800
    expected = (
        [(f"AB{i:06d}", _complete(n))
         for i, n in [(2, 1500), (3, 1563), (4, 1797), (5, 1800)]],
        [(f"AB{i:06d}", "no_complete_ORF", 0) for i in (1, 6, 7)]
        + [("AB000008", "multiple_ORFs", 2)],
    )
    for threads in [1, 3]:
        dest = tmp_path / str(threads)
        dest.mkdir()
        assert extract_orfs(
            rows, repo.src, dest, threads=threads, minimum_by_accession=minima
        ) == expected
    batch = tmp_path / "1/orf_work/batch_00001"
    unique, multiple, issues = read_batch(rows, ids, batch, minimum_by_accession=minima)
    assert (unique, issues) == expected
    assert len(multiple) == 2
    with pytest.raises(ValueError, match="Repeat extraction"):
        read_batch(rows, ids, batch)
    with pytest.raises(ValueError, match="Repeat extraction"):
        read_batch(rows, ids, batch, minimum_by_accession={**minima, "AB000006": 1500})
    rows[0] = ("AB000001.1", _complete(1500))
    with pytest.raises(ValueError, match="Repeat extraction"):
        read_batch(rows, ids, batch, minimum_by_accession=minima)


def test_no_minimum_keeps_legacy_outputs(repo, tmp_path):
    rows = [("AB123456.1", _complete(1563))]
    assert extract_orfs(rows, repo.src, tmp_path) == (
        [], [("AB123456", "no_complete_ORF", 0)]
    )
    assert not list(tmp_path.rglob("short_orfs.tsv"))


@pytest.mark.parametrize("mapping", [
    {"AB123456": 1497}, {"AB123456": 1500.0}, {"AB123456": True},
    {"AB123456.1": 1500}, {"AB111111": 1500}, [],
])
def test_invalid_minimum_fails_before_work(tmp_path, mapping):
    with pytest.raises(ValueError):
        extract_orfs([("AB123456.1", _complete(1500))], tmp_path, tmp_path,
                     minimum_by_accession=mapping)
    assert not list(tmp_path.iterdir())


def test_short_validation_keeps_quality_checks():
    seq = _complete(1500)
    validate_extraction(seq, "short", minimum=1500)
    with pytest.raises(InvalidORF1):
        validate_extraction(seq, "legacy")
    for invalid in (_complete(1497), seq[1:], seq[:-3] + "CAA", "TTT" + seq[3:],
                    seq[:6] + "TGA" + seq[9:], seq[:6] + "TAR" + seq[9:]):
        with pytest.raises(InvalidORF1):
            validate_orf1(invalid, "short", minimum=1500)
