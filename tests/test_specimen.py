import json
from xml.etree import ElementTree as ET

import pytest

from scanellome_db.specimen import parse_specimen


def record(*qualifiers, extra=""):
    fields = "".join(
        f"<GBQualifier><GBQualifier_name>{name}</GBQualifier_name>"
        f"<GBQualifier_value>{value}</GBQualifier_value></GBQualifier>"
        for name, value in qualifiers
    )
    return ET.fromstring(
        "<GBSeq><GBSeq_accession-version>XY000001.2</GBSeq_accession-version>"
        f"<GBFeature><GBFeature_key>source</GBFeature_key>{fields}</GBFeature>{extra}</GBSeq>"
    )


@pytest.mark.parametrize("value, label", [
    ("PLASMA", "Plasma"), ("blood serum", "Serum"), ("whole blood", "Whole blood"),
    ("blood", "Blood"), ("faeces", "Stool"), ("human saliva", "Saliva"),
    ("oral and nasal swab", "Oral and nasal swab"), ("oral swab", "Oral swab"),
    ("skin swab", "Skin swab"), ("anal swab", "Anal swab"), ("nasal swab", "Nasal swab"),
    ("serum/plasma", ""), ("not provided", ""), ("unreported matrix", ""),
])
def test_specimen_labels(value, label):
    assert parse_specimen(record(("isolation_source", value)))["sample_type"] == label


def test_specimen_preserves_descriptions_without_inferring_a_mixed_source():
    row = parse_specimen(record(("isolation_source", "Blood"), ("isolation_source", "Blood"),
                                ("tissue_type", "lung tissue"), ("isolation_source", "missing: data")))
    assert row["sample_type"] == ""
    assert row["isolation_source"] == ["Blood"]
    assert row["tissue_type"] == ["lung tissue"]
    assert parse_specimen(record(("tissue_type", "lung tissue")))["sample_type"] == "Lung"


def test_specimen_allowlist_and_links():
    row = parse_specimen(record(
        ("db_xref", "BioSample:SAMN123456"), ("db_xref", "BioProject:invalid"),
        ("note", "private"), ("host", "private"),
        extra="""<GBSeq_project>PRJNA123456</GBSeq_project>
        <GBSeq_xrefs><GBXref><GBXref_dbname>BioSample</GBXref_dbname>
        <GBXref_id>SAMN123456</GBXref_id></GBXref></GBSeq_xrefs>
        <GBFeature><GBFeature_key>misc_feature</GBFeature_key>
        <GBQualifier><GBQualifier_name>tissue_type</GBQualifier_name>
        <GBQualifier_value>private</GBQualifier_value></GBQualifier></GBFeature>
        <GBSeq_sequence>private</GBSeq_sequence>"""))
    assert row == dict(accession_version="XY000001.2", sample_type="", tissue_type=[],
                       isolation_source=[], biosample=["SAMN123456"], bioproject=["PRJNA123456"],
                       references=[])


def test_specimen_reference_roles_and_privacy():
    row = parse_specimen(record(extra="""
    <GBSeq_references>
      <GBReference><GBReference_authors><GBAuthor>B</GBAuthor><GBAuthor>A</GBAuthor></GBReference_authors>
        <GBReference_consortium>Consortium X</GBReference_consortium>
        <GBReference_title>Example</GBReference_title>
        <GBReference_journal>Example journal</GBReference_journal>
        <GBReference_pubmed>12345</GBReference_pubmed>
        <GBReference_xref><GBXref><GBXref_dbname>doi</GBXref_dbname>
        <GBXref_id>10.1234/demo</GBXref_id></GBXref></GBReference_xref>
      </GBReference>
      <GBReference><GBReference_title>Direct Submission</GBReference_title>
        <GBReference_authors><GBAuthor>C</GBAuthor></GBReference_authors>
        <GBReference_journal>Submitted (13-MAY-2024) private</GBReference_journal>
        <GBReference_remark>private</GBReference_remark></GBReference>
      <GBReference><GBReference_journal>Unpublished</GBReference_journal></GBReference>
      <GBReference><GBReference_journal>Patent: XX</GBReference_journal></GBReference>
      <GBReference><GBReference_journal>Submitted (31-FEB-2025) private</GBReference_journal></GBReference>
    </GBSeq_references>"""))
    article, submit, unpublished, patent, invalid = row["references"]
    assert article == dict(authors=["B", "A"], consortium="Consortium X", title="Example",
                           journal="Example journal", pubmed="12345", doi="10.1234/demo",
                           kind="publication", submission_date="")
    assert submit["kind"] == "submission" and submit["authors"] == ["C"]
    assert submit["submission_date"] == "2024-05-13" and submit["journal"] == ""
    assert invalid["submission_date"] == "" and "private" not in json.dumps(row)
    assert unpublished["kind"] == "unpublished" and patent["kind"] == "patent"


def test_specimen_requires_sequence_version():
    with pytest.raises(ValueError, match="versioned"):
        parse_specimen(ET.fromstring("<GBSeq><GBSeq_accession-version>XY000001</GBSeq_accession-version></GBSeq>"))


def test_explicit_sample_description_does_not_guess_the_collection_method():
    for description, expected in [("oral", "Oral specimen"), ("healthy plasma", "Plasma"),
                                   ("human blood sample b4-1221", "Blood"), ("mixed oral and plasma", ""),
                                   ("Japanese macaque", ""), ("unknown", ""), ("human milk", "Breast milk")]:
        assert parse_specimen(record(("isolation_source", description)))["sample_type"] == expected
