import json
import shutil

import pytest

from scanellome_db.acquisition import import_fasta, select_inputs
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate, review_key
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import as_dictionary, migrate_bytes, parse

GENUS = "Alphatorquevirus"
FIRST = GENUS + "-hominid1"
SECOND = GENUS + "-hominid2"
QUERY = "ATG" + "CAACAG" * 299 + "TAA"
ACC = "XY123456"
KEY = review_key(ACC, QUERY)


@pytest.fixture
def registered(repo):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    folder = repo.src / f"db_{GENUS}-B" / SECOND
    folder.mkdir(parents=True)
    other = "ATG" + "CAG" * 598 + "TAA"
    write_fasta(folder / "AB000100.fasta", [("AB000100", other)])
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    header = f"AB000100,GENUS={GENUS},GROUP=2,SPECIES={GENUS}_hominid2,GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=False"
    write_fasta(published, [*read_fasta(published), (header, other)])
    with (repo.src / "lookUpTable/ICTV.csv").open("a") as stream:
        stream.write(SECOND + ",False\n")
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    return repo


def process(repo, folder, *, genome=False, host="Homo_sapiens"):
    source = folder / "incoming.fasta"
    records = [(ACC, QUERY), ("XY123457", "ATG" + "CAA" * 598 + "TAA")]
    if genome:
        records = [(name, "TAA" + seq + "TAA") for name, seq in records]
    write_fasta(source, records)
    snapshot = folder / "input"
    info = import_fasta(repo, GENUS, source, snapshot, orf1=not genome, host=host)
    result = candidate_cycle(repo, ["alpha"], folder / "cycle", input=snapshot, version="2026.1")
    assert result["status"] == "ready", result
    work, _ = select_inputs(repo, info, CurationPolicy.load(repo.curation))
    assert not work[GENUS]
    return load_candidate(repo, GENUS)["files"]


def decide(repo, output, action, species="", key=KEY):
    request = dict(action=action, review_id=key, species=species, actor="tester")
    return candidate_cycle(repo, ["alpha"], output, refresh_only=True, resolution=request)


def check_registry(repo, expected):
    entries = parse(repo.history.read_bytes())
    assert entries[ACC].status == expected
    assert entries[ACC].in_database == (expected == "integrated")
    assert json.loads((repo.src / "accessions.json").read_bytes()) == as_dictionary(entries)


def fake_screen(monkeypatch, status="no_signal"):
    def screen(cases, sequences, baseline, comparator, output):
        assert set(cases) == {ACC}
        assert sequences[ACC] == QUERY and set(cases[ACC]) == {FIRST, SECOND}
        return {ACC: dict(status=status, species=sorted(cases[ACC]))}
    monkeypatch.setattr("scanellome_db.candidate_review.run_screen", screen)


def test_missing_tool_holds_cross_group_hit_and_allows_exclusion(registered, tmp_path, monkeypatch):
    repo = registered
    def unavailable(*args, **kwargs):
        raise ValueError("missing 3SEQ")

    monkeypatch.setattr("scanellome_db.recombination.ScreenTools.check", unavailable)
    files = process(repo, tmp_path)
    record = json.loads(files["review.json"])["records"][KEY]
    assert record["status"] == "open" and "multiple_species" in record["reasons"]
    assert record["recombination"]["status"] == "incomplete"
    assert set(record["recombination"]["species"]) == {FIRST, SECOND}
    assert ACC.encode() not in files["all_sequences.fasta"]
    assert ACC.encode() not in files["representatives.fasta"]
    assert b"XY123457" in files["all_sequences.fasta"]
    assert not list(repo.src.glob(f"db_*/*/{ACC}*.fasta"))
    check_registry(repo, "review")
    with pytest.raises(ValueError):
        decide(repo, tmp_path / "premature", "release", FIRST)
    assert decide(repo, tmp_path / "exclude", "exclude")["status"] == "ready"
    check_registry(repo, "excluded")
    after = load_candidate(repo, GENUS)["files"]
    assert json.loads(after["review.json"])["records"][KEY]["status"] == "rejected"
    assert ACC.encode() not in after["all_sequences.fasta"]
    with pytest.raises(ValueError):
        decide(repo, tmp_path / "stale", "release", SECOND)


def test_no_signal_requires_manual_release_of_exact_variant(registered, tmp_path, monkeypatch):
    repo = registered
    fake_screen(monkeypatch)
    published = {p.name: p.read_bytes() for p in repo.fasta.glob("*.fasta")}
    files = process(repo, tmp_path, genome=True, host="Pan_troglodytes")
    held = json.loads(files["review.json"])["records"]
    assert len(held) == 2 and held[KEY]["recombination"]["status"] == "no_signal"
    check_registry(repo, "review")
    other = next(key for key in held if key != KEY)
    with pytest.raises(ValueError):
        decide(repo, tmp_path / "genome", "release", FIRST, other)
    with pytest.raises(ValueError):
        decide(repo, tmp_path / "wrong", "release", GENUS + "-hominid3")
    check_registry(repo, "review")
    assert decide(repo, tmp_path / "release", "release", SECOND)["status"] == "ready"
    check_registry(repo, "integrated")
    path = repo.src / f"db_{GENUS}-B" / SECOND / f"{ACC}.Pt.fasta"
    assert read_fasta(path) == [(ACC, QUERY)]
    files = load_candidate(repo, GENUS)["files"]
    assert all(row["status"] == "validated" for row in json.loads(files["review.json"])["records"].values())
    assert ACC.encode() in files["all_sequences.fasta"]
    assert json.loads(files["members.json"])[ACC]["status"] == "eligible"
    assert {p.name: p.read_bytes() for p in repo.fasta.glob("*.fasta")} == published
    assert not candidate_cycle(repo, ["alpha"], tmp_path / "repeat", refresh_only=True)["changed_files"]


def test_retry_uses_saved_orf_and_signal_stays_open(registered, tmp_path, monkeypatch):
    fake_screen(monkeypatch, "incomplete")
    process(registered, tmp_path)
    fake_screen(monkeypatch, "signal")
    assert decide(registered, tmp_path / "retry", "rescreen")["status"] == "ready"
    check_registry(registered, "review")
    files = load_candidate(registered, GENUS)["files"]
    row = json.loads(files["review.json"])["records"][KEY]
    assert row["status"] == "open" and row["recombination"]["status"] == "signal"
    assert ACC.encode() not in files["all_sequences.fasta"]


def test_release_rechecks_quality_without_changing_hold(registered, tmp_path, monkeypatch):
    from scanellome_db.candidate_quality import CandidateQualityGate, QualityDecision

    fake_screen(monkeypatch)
    before = process(registered, tmp_path)
    monkeypatch.setattr(CandidateQualityGate, "evaluate",
                        lambda *a, **kw: QualityDecision("possible_frameshift"))
    with pytest.raises(ValueError):
        decide(registered, tmp_path / "release", "release", SECOND)
    check_registry(registered, "review")
    assert not list(registered.src.glob(f"db_*/*/{ACC}*.fasta"))
    assert load_candidate(registered, GENUS)["files"] == before


def test_manual_withdrawal_and_restore_preserve_published_and_individual_files(registered, tmp_path):
    repo = registered
    target = "AB000100"
    original = parse(repo.history.read_bytes())[target]
    saved = {p: p.read_bytes() for p in [*repo.fasta.glob("*.fasta"), *repo.src.glob(f"db_*/*/{target}.fasta")]}
    request = dict(actor="curator", action="withdraw", accessions=[target], reason="suspected_recombinant")
    cycle = candidate_cycle(repo, ["alpha"], tmp_path / "first", version="2026.1", refresh_only=True, resolution=request)
    assert cycle["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    assert target.encode() not in bundle["files"]["all_sequences.fasta"]
    row = parse(repo.history.read_bytes())[target]
    assert row.in_database and row.status == "excluded" and row.reason == request["reason"]
    restore = dict(actor="curator", action="restore", accessions=[target], expected_state_sha256="0"*64)
    with pytest.raises(ValueError, match="Candidate changed"):
        candidate_cycle(repo, ["alpha"], tmp_path / "obsolete", refresh_only=True, resolution=restore)
    assert parse(repo.history.read_bytes())[target] == row
    restore["expected_state_sha256"] = bundle["state_sha256"]
    candidate_cycle(repo, ["alpha"], tmp_path / "next", refresh_only=True, resolution=restore)
    assert parse(repo.history.read_bytes())[target] == original
    assert target.encode() in load_candidate(repo, GENUS)["files"]["representatives.fasta"]
    assert all(p.read_bytes() == value for p, value in saved.items())


@pytest.mark.parametrize("new_hold", [False, True])
def test_historical_multiple_species_is_not_a_new_case(registered, tmp_path, monkeypatch, new_hold):
    from scanellome_db.pipeline import prepare_inputs, review

    fake_screen(monkeypatch)
    before = process(registered, tmp_path)
    ledger = json.loads(before["review.json"])
    assert ledger["records"][KEY]["status"] == "open"
    previous = registered.history.read_bytes()
    other = "XY123458"
    incoming = tmp_path / "next.fasta"
    write_fasta(incoming, [(ACC, QUERY), (other, QUERY if new_hold else "ATG" + "CAA" * 598 + "TAA")])
    snapshot, prepared, output = (tmp_path / name for name in ("snapshot", "screened", "review"))
    import_fasta(registered, GENUS, incoming, snapshot, orf1=True, host="Homo_sapiens")
    prepare_inputs(registered, snapshot, prepared, 1)
    screened = []

    def check(cases, sequences, baseline, comparator, folder):
        assert set(cases) == set(sequences) == {other}
        screened.extend(cases)
        return {other: dict(status="no_signal", species=cases[other])}

    monkeypatch.setattr("scanellome_db.candidate_review.run_screen", check)
    review(registered, snapshot, output, threads=1, candidate_mode=True, prepared_inputs=prepared)
    assert screened == ([other] if new_hold else [])
    assert (GENUS + "\t" + ACC + "\treview\tmultiple_species") in (output / "reports/decisions.tsv").read_text()
    assert registered.history.read_bytes() == previous
    assert load_candidate(registered, GENUS)["files"]["review.json"] == before["review.json"]


def test_current_hold_still_requires_matching_report(tmp_path):
    from scanellome_db.candidate_review import screen_new

    decisions = [(GENUS, ACC, "review", "multiple_species")]
    with pytest.raises(ValueError, match="Mismatch between multiple assignments"):
        screen_new(tmp_path, [(ACC, QUERY, GENUS, ACC)], {}, (), None, decisions)
