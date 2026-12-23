import pytest

from scanellome_db.candidate_state import sha
from scanellome_db.screening import genus_guide as guide
from scanellome_db.visualization.collect import canonical_fasta


def test_topology_concordance_and_conflict():
    labels = {"A1": ("Alpha", "A"), "A2": ("Alpha", "A"), "B1": ("Beta", "B"), "B2": ("Beta", "K")}
    sequences = {key: "ATGAAATAG" for key in [*labels, "Q1"]}

    def predict(text, molecule, checksum=None):
        result = dict(molecule=molecule, newick=text, tree_sha256=checksum or sha(text.encode()),
                      input_sha256=sha(canonical_fasta(sequences)))
        return guide.GenusGuide(result, sequences, molecule=molecule).predict("Q1", labels)

    nt = predict("((Q1:0.1,A1:0.2):0.1,A2:0.3,(B1:0.1,B2:0.1):1);", "nt")
    aa = predict("((B1:0.1,B2:0.1):0.5,((A1:0.2,Q1:0.1):0.1,A2:0.3):0.5);", "aa")
    assert guide.decide(nt, aa, study="Alpha")["genus"] == "Alpha"
    assert guide.decide(nt, aa, study="Beta")["method"] == "conflict"
    assert not guide.decide(nt, None, study="Alpha")["genus"]
    assert not guide.decide(nt, aa, partial=True)["genus"]
    assert not guide.decide(nt, dict(aa, genus="Beta"))["genus"]
    assert not guide.decide(nt, dict(aa, group="B"))["group"]
    assert predict("(Q1:0.1,A1:0.1,A2:0.1,B1:0.1,B2:0.1);", "nt") is None
    assert predict("((Q1:5,A1:0.2):0.1,A2:0.3,(B1:0.1,B2:0.1):1);", "nt") is None
    with pytest.raises(ValueError):
        predict("((Q1:0.1,A1:0.2):0.1,A2:0.3,(B1:0.1,B2:0.1):1);", "nt", "a"*64)


def test_missing_executable_keeps_cases_for_review(tmp_path, monkeypatch):
    def missing(*args, **kwargs):
        raise FileNotFoundError("missing")

    monkeypatch.setattr(guide, "_infer", missing)
    refs = {"A1": ("Alpha", "A", "ATGTAA"), "B1": ("Beta", "B", "ATGTTTTAA"), "A2": ("Alpha", "", "ATGGGGTAG")}
    assert guide.infer(refs, {"Q1": "ATGCCCTAA"}, tmp_path, 1)["Q1"]["error"]
    assert guide.decide(None, None, study="Alpha", unavailable=True)["method"] == "unavailable"


def test_hold_annotated_unknown_host_and_report_new_version(repo, tmp_path):
    from scanellome_db.acquisition import collect
    from scanellome_db.candidate_cycle import _persist_unclassified
    from scanellome_db.config import UNCLASSIFIED
    from scanellome_db.registry import migrate_bytes
    from scanellome_db.unclassified_curation import inventory, local_reader, destination
    from test_external_fasta import annotated
    from test_family_collection_2026_2 import Client

    key = "AB123499.1"
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    folder = tmp_path / "survey"
    info = collect(repo, ["unclassified"], folder, client=Client({
        key: annotated(key, None, host=None),
        "AB123498.1": annotated("AB123498.1", None, host="pig"),
        "AB123497.1": annotated("AB123497.1", None, host=None, partial=True),
    }), family_survey=True)
    assert info["host_review_sha256"]
    _persist_unclassified(repo, [], survey=(folder, info))
    info["searches"][UNCLASSIFIED]["all"]["ids"].append("AB123499.2")
    _persist_unclassified(repo, [], survey=(folder, info))
    rows, _ = inventory(local_reader(repo.root), "b"*40)
    row, = rows
    assert row["version"] == key and row["length"] == 1500
    assert not destination(row) and "Host review required" in row["flags"]
    assert "New GenBank version available: AB123499.2" in row["flags"]
