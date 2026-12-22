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


@pytest.mark.parametrize("orf1", [False, True])
def test_screen_uses_only_explicit_admissions(repo, tmp_path, orf1):
    from scanellome_db.pipeline import screen
    from scanellome_db.policy import CurationPolicy

    genus = "Hetorquevirus"
    rows = [("AB123456.1", _complete(1500)), ("AB123457.1", _complete(1500))]
    minima = {"AB123456": 1500, "AB123457": 1800, "AB123458": 1500}
    for options in [{}, {"minimum_by_accession": minima}]:
        ledger = []
        result = screen(repo, {genus: rows}, tmp_path / str(bool(options)), ledger, 1,
                        CurationPolicy(), orf1=orf1, snapshot={"files": {genus: options}})
        assert result == ([("AB123456", _complete(1500), genus, rows[0][0])] if options else [])
        assert {row[1] for row in ledger} == {h for h, _ in rows[len(result):]}


def test_short_orf1_approval_is_bound_to_accepted_sequence(repo, tmp_path, monkeypatch):
    from hashlib import sha256
    import json
    from unittest.mock import patch

    from scanellome_db import acquisition, application, pipeline
    from scanellome_db.config import save_json
    from scanellome_db.core import write_fasta
    from scanellome_db.policy import CurationPolicy
    from scanellome_db.registry import migrate_bytes, parse, refresh_json
    from test_family_collection_2026_2 import Client, record

    key, genus = "AB123456", "Hetorquevirus"
    species = genus + "-hominid1"
    original = "ACGCAA" + _complete(1500)
    corrected = _complete(1500)
    expected = sha256(corrected.encode()).hexdigest()
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    snapshot, output, prepared = [tmp_path / name for name in ("input", "review", "prepared")]
    version = key + ".1"
    xml = (record(version, "human").replace("agctnr", original)
           .replace("<GBSeq_length>6<", f"<GBSeq_length>{len(original)}<"))
    acquisition.collect(repo, ["unclassified"], snapshot, client=Client({version: xml}),
                        family_survey=True)
    decision = ({species: (96, "AC000003", 96, 100)}, species, "single_species", [], [])
    monkeypatch.setattr(pipeline.Classifier, "decide", lambda *a, **k: decision)
    pipeline.prepare_inputs(repo, snapshot, prepared, 1)
    info = pipeline.review(repo, snapshot, output, candidate_mode=True, threads=1,
                           prepared_inputs=prepared)
    assert info["short_orf1"] == {key: expected}
    with patch.object(application, "publish_file", side_effect=OSError), pytest.raises(OSError):
        application.apply_run(repo, output)
    path = output / "run.json"
    plan = json.loads(path.read_text())
    save_json(path, dict(plan, short_orf1={}))
    with pytest.raises(ValueError, match="journal"):
        application.apply_run(repo, output)
    save_json(path, dict(plan, short_orf1={key: sha256(original.encode()).hexdigest()}))
    with pytest.raises(ValueError, match="Staged short"):
        application.apply_run(repo, output)
    save_json(path, plan)
    assert application.apply_run(repo, output)["applied_sequences"] == 1
    assert application.apply_run(repo, output)["status"] == "applied"
    entry = parse(repo.history.read_bytes())[key]
    assert entry.source == "apply|orf1_minimum_1500=" + expected
    assert json.loads((repo.src / "accessions.json").read_bytes())[key]["sources"] == entry.source.split("|")

    def flags(patent):
        raw = {"genera": [genus],
               "searches": {genus: {"patent": {"ids": patent}, "synthetic": {"ids": []}}}}
        refs = pipeline.References(repo.src)
        return pipeline.reference_flags(repo, refs, raw, CurationPolicy())

    assert key not in flags([]).blocking
    assert flags([key]).reasons[key] == {"patent"}
    registry = repo.history.read_bytes()
    repo.history.write_bytes(registry.replace(entry.source.encode(), b"apply"))
    assert flags([]).reasons[key] == {"historical_boundary_warning"}
    with pytest.raises(ValueError, match="differs from the registry"):
        application.apply_run(repo, output)
    repo.history.write_bytes(registry)
    assert pipeline.check_references(pipeline.References(repo.src), output)["warnings"] == 0
    target, = repo.src.glob("db_He*/*/" + key + "*.fasta")
    write_fasta(target, [(key, corrected.replace("CAA", "CAG", 1))])
    assert flags([]).reasons[key] == {"historical_boundary_warning"}
    assert pipeline.check_references(pipeline.References(repo.src), output)["warnings"] == 1


@pytest.mark.parametrize("mapping", [{"AB123456": "0"}, {"AB123457": "a" * 64}])
def test_registry_rejects_invalid_short_orf1_admissions(mapping):
    from scanellome_db.registry import encode, update_bytes

    with pytest.raises(ValueError, match="admission"):
        update_bytes(encode({}), [], ["AB123456"], [], [], short_orf1=mapping)


def test_prepared_short_sequence_cannot_bypass_the_snapshot_minimum(tmp_path):
    from scanellome_db.config import save_json
    from scanellome_db.core import digest
    from scanellome_db.pipeline import _screened_inputs

    genus, key = "Hetorquevirus", "AB123456"
    work = {genus: [(key, _complete(1800))]}
    raw = {"files": {genus: {"minimum_by_accession": {key: 1800}}}}
    snapshot = tmp_path / "snapshot.json"
    save_json(snapshot, raw)
    save_json(tmp_path / "screen.json", dict(
        input_sha256=digest(snapshot), passing=[(key, _complete(1500), genus, key)], decisions=[]))
    with pytest.raises(InvalidORF1):
        _screened_inputs(tmp_path, tmp_path, work, [], tmp_path, raw)
