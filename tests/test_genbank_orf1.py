"""Tests for GenBank feature metadata. These records have no sequence data."""

from xml.etree import ElementTree as ET

import pytest

from scanellome_db.genbank_orf1 import screen_annotation


def feature(location, label="ORF1 protein", key="CDS", qualifier="product", **flags):
    rec = ET.Element("GBSeq")
    f = ET.SubElement(rec, "GBFeature")
    ET.SubElement(f, "GBFeature_key").text = key
    ET.SubElement(f, "GBFeature_location").text = location
    for name, value in flags.items():
        ET.SubElement(f, "GBFeature_" + name, value=value)
    for name, value in [(qualifier, label), ("codon_start", "2")]:
        q = ET.SubElement(f, "GBQualifier")
        ET.SubElement(q, "GBQualifier_name").text = name
        ET.SubElement(q, "GBQualifier_value").text = value
    return rec


@pytest.mark.parametrize(
    "location, flags, end",
    [
        ("<1..123", {}, "5prime"),
        ("2..>123", {}, "3prime"),
        ("<1..>123", {}, "both"),
        ("complement(<1..123)", {}, "3prime"),
        ("complement(2..>123)", {}, "5prime"),
        ("complement(join(<1..30,75..123))", {}, "3prime"),
        ("join(1..30,75..>123)", {}, "3prime"),
        ("1..123", {"partial5": "true"}, "5prime"),
        ("complement(1..123)", {"partial3": "true"}, "3prime"),
        ("1..123", {"partial3": "true", "partial5": "true"}, "both"),
    ],
)
def test_bounds_and_flags(location, flags, end):
    assert screen_annotation(feature(location, **flags)) == (
        "excluded", "partial_orf1_" + end, location
    )


@pytest.mark.parametrize(
    "label",
    ["ORF10", "ORF1a", "ORF2", "ORF1/ORF2", "ORF1/2", "pORF1", "capsid protein"],
)
def test_unrelated_or_ambiguous_label(label):
    assert screen_annotation(feature("<1..123", label)) == (
        "eligible", "no_orf1_annotation", ""
    )


@pytest.mark.parametrize("label", ["Orf-1", "ORF_1", "open reading frame 1"])
def test_gene_name(label):
    record = feature("<1..123", label, qualifier="gene")
    assert screen_annotation(record)[1] == "partial_orf1_5prime"


def test_codon_offset_and_other_features_do_not_exclude():
    rec = feature("1..123", partial5="false", partial3="false")
    rec.extend(feature("<1..111", key="gene"))
    rec.extend(feature("<1..111", qualifier="note"))
    rec.extend(feature("<1..111", label="ORF2"))
    assert screen_annotation(rec) == ("eligible", "orf1_not_marked_partial", "1..123")


def test_discordant_partial_ends_need_review():
    rec = feature("<1..123")
    rec.extend(feature("3..>123"))
    assert screen_annotation(rec) == (
        "review", "conflicting_orf1_annotations", "<1..123;3..>123"
    )
