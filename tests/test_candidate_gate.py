"""New candidates pass QC before they can become classification references."""

import csv
from pathlib import Path
import random
from types import SimpleNamespace

import pytest

from scanellome_db import pipeline, terminal_qc
from scanellome_db.acquisition import import_fasta
from scanellome_db.candidate_quality import CandidateQualityGate, QualityDecision, exclude_references
from scanellome_db.classify import References
from scanellome_db.config import GENERA, source_fingerprint
from scanellome_db.core import write_fasta


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def make_input(repo, tmp_path, ids):
    original = "ATG" + "CAA" * 598 + "TAA"
    fasta = tmp_path / "queries.fasta"
    write_fasta(fasta, [(acc, original) for acc in ids])
    folder = tmp_path / "input"
    import_fasta(repo, "he", fasta, folder, orf1=True, host="Homo_sapiens")
    return folder


def fake_quality(monkeypatch, rejected=()):
    rejected = set(rejected)
    calls = []
    def evaluate(self, acc, seq, species):
        assert not any(acc == key for rows in self.references.by_root.values() for _, key, _ in rows)
        calls.append(acc)
        decision = QualityDecision("possible_frameshift" if acc in rejected else "insufficient_peers")
        self._remember(acc, seq, species, decision)
        return decision
    monkeypatch.setattr(CandidateQualityGate, "evaluate", evaluate)
    return calls


def test_flagged_new_record_is_held_before_staging_and_does_not_block_peer(repo, tmp_path, monkeypatch):
    source = make_input(repo, tmp_path, ["NZ123456", "NZ123457"])
    calls = fake_quality(monkeypatch, ["NZ123456"])
    original_add = References.add
    added = []
    def add(self, species, acc, seq):
        assert acc != "NZ123456"
        added.append(acc)
        original_add(self, species, acc, seq)
    monkeypatch.setattr(References, "add", add)
    before = source_fingerprint(repo.src)
    output = tmp_path / "review"
    result = pipeline.review(repo, source, output, candidate_mode=True)
    decisions = {row["accession"]: row for row in table(output / "reports/decisions.tsv")}
    assert decisions["NZ123456"]["status"] == "review"
    assert decisions["NZ123456"]["reason"] == "candidate_qc:possible_frameshift"
    assert decisions["NZ123457"]["status"] == "candidate"
    assert added == ["NZ123457"] and calls == ["NZ123456", "NZ123457"]
    assert result["candidates"] == 1 and result["candidate_mode"]
    assert len(list((output / "staging/src").rglob("*.fasta"))) == 1
    assert "NZ123456" in (output / "reports/orf/Hetorquevirus/ORF1_candidates.fasta").read_text()
    assert source_fingerprint(repo.src) == before


def test_accepted_records_still_unlock_recursive_classification(repo, tmp_path, monkeypatch):
    source = make_input(repo, tmp_path, ["NZ123456", "NZ123457", "NZ123458"])
    fake_quality(monkeypatch, ["NZ123457"])
    genus = GENERA["he"]
    species = genus + "-hominid1"
    visits = []
    class Classifier:
        def __init__(self, refs, compare, statuses):
            self.refs, self.group_cache = refs, {}
        def decide(self, acc, seq, genus):
            names = {key for rows in self.refs.by_root.values() for _, key, _ in rows}
            assert "NZ123457" not in names
            visits.append(acc)
            if acc == "NZ123456" and "NZ123458" not in names:
                return {}, None, "no_species", [], ["test"]
            ref = "NZ123458" if acc == "NZ123456" else "AC000003"
            return {species: (95.0, ref, 1710, 1800)}, species, "single_species", [], ["test"]
        def forget(self, acc):
            pass
    monkeypatch.setattr(pipeline, "Classifier", Classifier)
    output = tmp_path / "review"
    pipeline.review(repo, source, output, candidate_mode=True)
    rows = {row["accession"]: row for row in table(output / "reports/candidates.tsv")}
    assert set(rows) == {"NZ123456", "NZ123458"}
    assert rows["NZ123456"]["reference"] == "NZ123458"
    assert rows["NZ123456"]["pass"] == "2"
    assert visits == ["NZ123456", "NZ123457", "NZ123458", "NZ123456"]


def test_query_errors_are_reviewed_while_other_queries_continue(repo, tmp_path, monkeypatch):
    source = make_input(repo, tmp_path, ["NZ123456", "NZ123457"])
    fake_quality(monkeypatch)
    original = pipeline.Classifier.decide
    def decide(self, acc, seq, genus):
        if acc == "NZ123456":
            raise ValueError("invalid query translation")
        return original(self, acc, seq, genus)
    monkeypatch.setattr(pipeline.Classifier, "decide", decide)
    output = tmp_path / "review"
    pipeline.review(repo, source, output, candidate_mode=True)
    decisions = {row["accession"]: row for row in table(output / "reports/decisions.tsv")}
    assert decisions["NZ123456"]["status"] == "review"
    assert decisions["NZ123456"]["reason"].startswith("classification_error:")
    assert decisions["NZ123457"]["status"] == "candidate"


def test_explicit_holds_filter_species_and_group_views_without_editing_files(repo):
    before = source_fingerprint(repo.src)
    refs = References(repo.src)
    assert exclude_references(refs, {"AC000000"}) == {"AC000000"}
    buckets = list(refs.by_root.values()) + [rows for groups in refs.groups.values() for rows in groups.values()]
    assert all(acc != "AC000000" for rows in buckets for _, acc, _ in rows)
    assert source_fingerprint(repo.src) == before


def test_candidate_previous_metadata_path_is_used(repo, tmp_path, monkeypatch):
    source = make_input(repo, tmp_path, ["NZ123456"])
    fake_quality(monkeypatch)
    previous = tmp_path / "representatives.fasta"
    previous.write_bytes((repo.fasta / "Hetorquevirus_2025.3.fasta").read_bytes())
    original = pipeline.prior
    selected = []
    def prior(repository, genus, path=None):
        if genus == GENERA["he"]:
            selected.append(path)
        return original(repository, genus, path)
    monkeypatch.setattr(pipeline, "prior", prior)
    pipeline.review(repo, source, tmp_path / "review", candidate_mode=True,
                    previous_by_genus={GENERA["he"]: previous})
    assert selected == [previous]


def test_real_terminal_gate_uses_original_rules_for_one_query(monkeypatch):
    rng = random.Random(31)
    codons = [rng.choice(("GCT", "CAA", "GTT", "CGT", "TGT", "GAA", "AAA", "CCT")) for _ in range(598)]
    for i in range(5):
        codons[10 + i] = "GCT"
    entries = []
    for i in range(5):
        changed = list(codons)
        changed[10 + i] = "GCC"
        entries.append(("species", f"AC12345{i}", "ATG" + "".join(changed) + "TAA"))
    refs = SimpleNamespace(by_root={"db": entries})
    gate = CandidateQualityGate(refs)
    query = "ATG" + "".join(codons) + "CAA" * 40 + "TAA"
    original = terminal_qc._compare
    comparisons = []
    def compare(*args):
        comparisons.append(args[0])
        return original(*args)
    monkeypatch.setattr(terminal_qc, "_compare", compare)
    result = gate.evaluate("NZ123456", query, "species")
    assert result.status == "long_c_terminus" and result.support >= 3
    assert not result.accepted
    assert comparisons == ["NZ123456"] * 5
    assert refs.by_root["db"] == entries
    clean = gate.evaluate("NZ123457", entries[0][2], "species")
    assert clean.accepted


def test_one_bad_qc_query_does_not_poison_following_query():
    refs = SimpleNamespace(by_root={"db": [("species", "AC123456", "ATGCAATAA")]})
    gate = CandidateQualityGate(refs)
    invalid = gate.evaluate("NZ123456", "ATGTARTAA", "species")
    assert invalid.status == "invalid_orf" and not invalid.accepted
    clean = gate.evaluate("NZ123457", "ATGCAATAA", "species")
    assert clean.status == "insufficient_peers" and clean.accepted


def test_invalid_historical_species_does_not_block_other_species_in_candidate_mode(repo, tmp_path, monkeypatch):
    genus = GENERA["he"]
    original = repo.src / f"db_{genus}-NA/{genus}-hominid1/AC000003.fasta"
    write_fasta(original, [("AC000003", "ATGTARTAA")])
    species = genus + "-hominid2"
    folder = repo.src / f"db_{genus}-NA" / species
    folder.mkdir()
    seq = "ATG" + "CAA" * 598 + "TAA"
    write_fasta(folder / "AC888888.fasta", [("AC888888", seq)])
    with (repo.src / "lookUpTable/ICTV.csv").open("a") as stream:
        stream.write(species + ",True\n")
    with (repo.fasta / f"{genus}_2025.3.fasta").open("a") as stream:
        stream.write(f">AC888888,GENUS={genus},GROUP=n/a,SPECIES={genus}_hominid2,GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True\n{seq}\n")
    source = make_input(repo, tmp_path, ["NZ123456"])
    fake_quality(monkeypatch)
    with pytest.raises(ValueError, match="No valid reference"):
        pipeline.review(repo, source, tmp_path / "strict")
    before = source_fingerprint(repo.src)
    output = tmp_path / "candidate"
    result = pipeline.review(repo, source, output, candidate_mode=True)
    assert result["candidates"] == 1
    assert result["reference_check"]["unavailable_labels"] == [genus + "-hominid1"]
    assert table(output / "reports/candidates.tsv")[0]["species"] == species
    assert table(output / "reports/reference_unavailable.tsv")[0]["label"] == genus + "-hominid1"
    assert source_fingerprint(repo.src) == before
    assert "ATGTARTAA" in original.read_text()
