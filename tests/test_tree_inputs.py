"""Grouped tree metadata and preflight diagnostics."""

from pathlib import Path
import json

import pytest

from scanellome_db.config import GENERA
from scanellome_db.core import write_fasta
from scanellome_db.registry import Entry, encode, migrate_bytes, parse
from scanellome_db.visualization.collect import TreeInputError, inspect_genus, read_genus
from scanellome_db.visualization.protein import ORF1Error, translate_orf1
from scanellome_db.visualization.trees import build, make, record


def test_alpha_directory_group_preserves_fasta_group_notation(repo):
    genus = GENERA["alpha"]
    source = repo.src / f"db_{genus}-A"
    source.rename(repo.src / f"db_{genus}-F")
    representatives = repo.fasta / f"{genus}_2025.3.fasta"
    representatives.write_text(representatives.read_text().replace(",GROUP=1,", ",GROUP=3c,"))
    report = inspect_genus(repo.root, genus, "2025.3")
    assert report["ready"] and report["issues"] == []
    assert report["groups"] == {"F": 1}
    _, metadata, stats = read_genus(repo.root, genus, "2025.3")
    assert metadata["AC000000"]["group"] == "F"
    assert stats["groups"] == {"F": 1}
    assert ",GROUP=3c," in representatives.read_text()


def test_small_genus_has_no_artificial_group(repo):
    genus = GENERA["samek"]
    report = inspect_genus(repo.root, genus, "2025.3")
    assert report["ready"] and report["groups"] == {}
    _, metadata, stats = read_genus(repo.root, genus, "2025.3")
    assert all("group" not in item for item in metadata.values())
    assert "groups" not in stats


def test_preflight_separates_local_omissions_and_fatal_errors(repo, tmp_path, monkeypatch):
    genus = GENERA["alpha"]
    folder = repo.src / f"db_{genus}-A/{genus}-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", "ATGTARTAA")])
    write_fasta(folder / "XY123457.fasta", [("XY123457", "ATGNNNTAA")])
    write_fasta(folder / "wrong_name.fasta", [("XY123458", "ATGCAAT")])
    entries = parse(migrate_bytes(repo.root))
    entries["AC000000"] = Entry("deferred", "manual_review", True, True, "test")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    representatives = repo.fasta / f"{genus}_2025.3.fasta"
    representatives.write_text(representatives.read_text().replace(",GROUP=1,", ",GROUP=2,"))
    before = {path: path.read_bytes() for path in repo.root.rglob("*") if path.is_file()}
    monkeypatch.setattr("scanellome_db.visualization.trees.tool_version", lambda *_: pytest.fail("Tools ran before preflight"))
    report = inspect_genus(repo.root, genus, "2025.3")
    assert report["ready"]
    assert report["counts"]["included_sequences"] == 1
    assert report["counts"]["included_representatives"] == 0
    fasta, meta, stats = read_genus(repo.root, genus, "2025.3")
    assert fasta == b">XY123457\nATGNNNTAA\n"
    assert not meta["XY123457"]["representative"]
    assert stats["review"]["with_x"] == 1
    assert {row["code"] for row in report["warnings"]} == {"orf1_ambiguity", "species_without_representative"}
    codes = {issue["code"] for issue in report["issues"]}
    assert codes >= {"orf1_translation", "orf1_frame", "accession_filename", "blocked_accession", "representative_group"}
    assert report["counts"]["issues"] == len(report["issues"])
    assert report["counts"]["sequences"] == 4
    assert inspect_genus(repo.root, genus, "2025.3") == report
    assert before == {path: path.read_bytes() for path in repo.root.rglob("*") if path.is_file()}
    (repo.src / "accessions.tsv").write_text("broken registry")
    report = inspect_genus(repo.root, genus, "2025.3")
    assert not report["ready"]
    assert [row["code"] for row in report["issues"] if row["severity"] == "error"] == ["invalid_registry"]
    before = {path: path.read_bytes() for path in repo.root.rglob("*") if path.is_file()}
    with pytest.raises(TreeInputError) as raised:
        build(repo.root, genus, "2025.3", "a" * 40, tmp_path / "tree.json")
    assert raised.value.report == report
    assert not (tmp_path / "tree.json").exists()
    assert before == {path: path.read_bytes() for path in repo.root.rglob("*") if path.is_file()}


def test_preflight_honors_legacy_curation(repo):
    repo.curation.write_text("accession\tstatus\treason\nAC000000\texcluded\tpatent\n")
    report = inspect_genus(repo.root, GENERA["alpha"], "2025.3")
    assert not report["ready"]
    assert any(row["code"] == "blocked_accession" and row["accession"] == "AC000000" for row in report["issues"])


def test_preflight_continues_after_bad_representative_record(repo):
    genus = GENERA["alpha"]
    path = repo.fasta / f"{genus}_2025.3.fasta"
    path.write_text(">XY123459\nATG---TAA\n" + path.read_text())
    report = inspect_genus(repo.root, genus, "2025.3")
    assert report["counts"]["representatives"] == 1
    assert any(row["code"] == "invalid_fasta" and row["accession"] == "XY123459" for row in report["issues"])
    assert not any(row["code"] == "species_without_representative" for row in report["issues"])


def test_internal_stop_and_ambiguous_translation_have_distinct_reports():
    with pytest.raises(ORF1Error) as stop:
        translate_orf1("ATGTARTAA", "XY123456")
    with pytest.raises(ORF1Error) as unknown:
        translate_orf1("ATGNNNTAA", "XY123457")
    assert stop.value.code == "orf1_translation"
    assert unknown.value.code == "orf1_ambiguity"
    assert translate_orf1("ATGGCNTAA", "XY123458") == "MA"


def test_group_trait_does_not_merge_disjoint_clades(tmp_path):
    folder = tmp_path / GENERA["alpha"]
    folder.mkdir()
    info = {
        "a": {"species": "homin1", "group": "A", "representative": True},
        "b": {"species": "homin2", "group": "B", "representative": True},
        "c": {"species": "homin1", "group": "A", "representative": True},
        "d": {"species": "homin2", "group": "B", "representative": True},
    }
    (folder / "metadata.json").write_text(json.dumps(info))
    (folder / "tree.nwk").write_text("((a:1,b:1):1,(c:1,d:1):1);")
    (folder / "align.log").write_text("Strategy: FFT-NS-2\n")
    (folder / "tree.log").write_text("Bad splits: 0/2\nUnique: 1/4\n")
    (folder / "aligned-aa.fasta").write_text("".join(f">{key}\nMQ\n" for key in info))
    (folder / "aligned-codons.fasta").write_text("".join(f">{key}\nATGCAA\n" for key in info))
    number = {"n": 4, "r": 4, "sp": 2, "unique": 1, "groups": {"A": 2, "B": 2}, "rep_version": "2026.1"}
    result = make(folder, number, "2026.1", "a" * 40, "2026-01-01", "7.0", "2.0")
    assert result["groups"] == {"A": 2, "B": 2}
    assert result["json"]["meta"]["display_defaults"]["color_by"] == "group"
    assert result["json"]["meta"]["filters"] == ["group", "species", "representative"]
    pending = [result["json"]["tree"]]
    tips = {}
    while pending:
        node = pending.pop()
        if node.get("children"):
            assert "group" not in node["node_attrs"]
            pending.extend(node["children"])
        else:
            tips[node["name"]] = node["node_attrs"]["group"]["value"]
    assert tips == {"a": "A", "b": "B", "c": "A", "d": "B"}


def test_deep_tree_conversion_uses_iterative_traversal(tmp_path):
    folder = tmp_path / GENERA["alpha"]
    folder.mkdir()
    count = 1200
    names = [f"AC{i:06d}" for i in range(count)]
    info = {name: {"species": "homin1", "group": "A", "representative": True} for name in names}
    (folder / "metadata.json").write_text(json.dumps(info))
    newick = f"{names[0]}:0"
    for name in names[1:]:
        newick = f"({newick},{name}:0):0"
    (folder / "tree.nwk").write_text(newick + ";")
    tree, species = record(folder, {"n": count, "r": count, "sp": 1, "groups": {"A": count}})
    observed, pending = set(), [tree]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            observed.add(node["name"])
    assert observed == set(names)
    assert species == {"homin1": count}


@pytest.mark.parametrize("slug,taxon", [
    ("beta", "Unclassified-TTMV-047K"),
    ("gamma", "Unclassified-TTMDV-003D"),
    ("gamma", "Unclassified-TTMDV-012C"),
])
def test_unclassified_representative_uses_full_directory_label(repo, slug, taxon):
    genus = GENERA[slug]
    root = repo.src / f"db_{genus}-A"
    (root / (genus + "-hominid1")).rename(root / taxon)
    release = repo.fasta / f"{genus}_2025.3.fasta"
    release.write_text(release.read_text().replace(genus + "_hominid1", taxon))
    _, metadata, stats = read_genus(repo.root, genus, "2025.3")
    assert stats["r"] == 1 and stats["review"]["exclusions"] == []
    assert next(iter(metadata.values()))["species"] == taxon

    release.write_text(release.read_text().replace(taxon, genus + "_" + taxon))
    report = inspect_genus(repo.root, genus, "2025.3")
    assert {issue["code"] for issue in report["issues"]} == {"representative_assignment", "empty_database"}


def test_beta_legacy_name_is_specific_to_accession_and_species(repo):
    from scanellome_db.metadata import database_records
    from scanellome_db.visualization.release_hosts import _individual_metadata

    genus = GENERA["beta"]
    folder = repo.src / f"db_{genus}-A/{genus}-homini25"
    folder.mkdir()
    table = repo.src / "lookUpTable/ICTV.csv"
    table.write_text(table.read_text() + f"{genus}-homini25,True\n")
    name = "Torque_teno_mini_virus_25_XY123456.fasta"
    write_fasta(folder / name, [("XY123456,HOST=Stored_host", "ATGCAATAA")])
    records, _ = database_records(repo, genus, {}, preview_labels={})
    assert "XY123456" in records
    _, metadata, _ = read_genus(repo.root, genus, "2025.3")
    assert metadata["XY123456"]["species"] == "homini25"
    hosts, _ = _individual_metadata(repo.src, genus, {"XY123456"})
    assert hosts == {"XY123456": "Stored_host"}
    for other in (name.replace("_25_", "_24_"), name.replace("XY123456", "XY123457"),
                  name.replace(".fasta", ".Pt.fasta")):
        (folder / name).rename(folder / other)
        report = inspect_genus(repo.root, genus, "2025.3")
        assert [row["code"] for row in report["issues"]] == ["accession_filename"]
        with pytest.raises(ValueError, match="Inconsistent individual file"):
            database_records(repo, genus, {}, preview_labels={})
        (folder / other).rename(folder / name)
