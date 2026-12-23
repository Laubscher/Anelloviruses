"""Offline contract for the reference-only, non-catalogue panel."""

from copy import deepcopy
import csv
import json
from pathlib import Path
from shutil import copytree
from xml.etree import ElementTree as ET

import pytest

from scanellome_db.mirror_catalog import CATALOGUE, genera, require_publishable
from scanellome_db.screening import external_panel as panel


ROOT = Path(__file__).resolve().parents[1]
G = "Chitorquevirus"


def record(dna="ATGGCCTAA", location="1..9", **labels):
    root = ET.Element("GBSeq")
    for name, value in {"primary-accession": "AA1", "accession-version": "AA1.2", "sequence": dna,
                        "length": str(len(dna)), "division": "VRL", "taxonomy": "Anelloviridae; " + G}.items():
        ET.SubElement(root, "GBSeq_" + name).text = value
    cds = ET.SubElement(root, "GBFeature")
    ET.SubElement(cds, "GBFeature_key").text = "CDS"
    ET.SubElement(cds, "GBFeature_location").text = location
    for key, value in {"translation": "MA", **labels}.items():
        q = ET.SubElement(cds, "GBQualifier")
        ET.SubElement(q, "GBQualifier_name").text = key
        ET.SubElement(q, "GBQualifier_value").text = value
    return root


def test_annotated_strand_note_and_alternative_start_preserved():
    row = record("TTAGGCCAG", "complement(1..9)", note="unnamed protein product; ORF1")
    assert panel.extract_cds(row, G) == ("CTGGCCTAA", "complement(1..9)", "")
    assert panel.extract_cds(row, "Gyrovirus")[2] == "no_explicit_cds"
    assert panel.extract_cds(record(product="VP1"), "Gyrovirus")[0] == "ATGGCCTAA"


@pytest.mark.parametrize("options,reason", [
    ({"product": "ORF10"}, "no_explicit_cds"),
    ({"note": "potential similarity to ORF1"}, "no_explicit_cds"),
    ({"product": "ORF1/2"}, "no_explicit_cds"),
    ({"product": "ORF1", "gene": "ORF3"}, "no_explicit_cds"),
    ({"product": "ORF1", "location": "1..>9"}, "partial_cds"),
    ({"product": "ORF1", "location": "1..10"}, "out_of_bounds"),
    ({"product": "ORF1", "location": "join(1..3,4..9)"}, "unsupported_location"),
    ({"product": "ORF1", "codon_start": "2"}, "unsupported_cds"),
    ({"product": "ORF1", "pseudo": ""}, "unsupported_cds"),
    ({"product": "ORF1", "translation": "MM"}, "unverified_translation"),
    ({"product": "ORF1", "dna": "ATGTAGTAA"}, "invalid_cds"),
    ({"product": "ORF1", "dna": "ATGNNNTAA"}, "ambiguous_translation"),
])
def test_exclude_without_unambiguous_documented_cds(options, reason):
    assert panel.extract_cds(record(**options), G) == ("", "", reason)


def test_duplicate_annotations_do_not_choose_a_cds():
    entry = record(gene="ORF1")
    entry.append(deepcopy(entry.find("GBFeature")))
    assert panel.extract_cds(entry, G)[2] == "multiple_cds"


def test_reference_only_snapshot():
    rows = panel.load_panel(ROOT)
    assert {g for g, _ in rows.values()} == genera() - CATALOGUE
    assert len(rows) == 139
    with (ROOT / panel.PANEL / "manifest.tsv").open() as source:
        manifest = list(csv.DictReader(source, delimiter="\t"))
    assert len(manifest) == 144
    assert next(row["source_host"] for row in manifest if row["genus"] == G) == "Indri indri"
    assert {row["reason"] for row in manifest if row["status"] == "excluded"} == {
        "ambiguous_translation", "partial_cds", "no_explicit_cds",
    }
    for key in rows:
        with pytest.raises(ValueError, match="External ICTV exemplar"):
            require_publishable([key])


def test_rebuild_and_fail_closed(tmp_path, monkeypatch):
    monkeypatch.setattr(panel, "_catalogue", lambda: {"AA1": (G, G + " test")})
    output = tmp_path / panel.PANEL

    class Client:
        def request(self, *args, **kwargs):
            return ET.tostring(response)

    response = ET.Element("GBSet")
    assert panel.load_panel(tmp_path) == {}
    with pytest.raises(ValueError, match="Missing"):
        panel.build(Client(), output)
    assert not output.exists()
    response.append(record(product="ORF1"))
    assert panel.build(Client(), output) == panel.load_panel(tmp_path) == {"AA1": (G, "ATGGCCTAA")}
    with pytest.raises(FileExistsError):
        panel.build(Client(), output)


@pytest.mark.parametrize("failure", ["checksum", "substitution", "missing", "extra", "symlink"])
def test_tampered_panel_rejected(tmp_path, failure):
    folder = copytree(ROOT / panel.PANEL, tmp_path / panel.PANEL)
    path = folder / (G + ".fasta")
    if failure == "checksum":
        path.write_bytes(b"")
    elif failure == "substitution":
        path.write_text(path.read_text().replace(G, "Alphatorquevirus"))
        files = {p.name: p.read_bytes() for p in folder.iterdir() if p.name != "checksums.json"}
        (folder / "checksums.json").write_text(json.dumps(panel._checksums(files)))
    elif failure == "missing":
        path.unlink()
    elif failure == "extra":
        (folder / "new.fasta").write_bytes(b"")
    else:
        path.unlink()
        path.symlink_to(ROOT / panel.PANEL / path.name)
    with pytest.raises(ValueError):
        panel.load_panel(tmp_path)
