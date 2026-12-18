import json
from xml.etree import ElementTree as ET

import pytest

from scanellome_db.acquisition import collect, fetch, load_snapshot
from scanellome_db.policy import CurationPolicy
from scanellome_db.sample_metadata import parse_sample, read_samples, validate_samples
from test_partial_collection import Client, GENUS, PARTIAL


EMPTY = dict(source_host="NA", collection_date="NA", country="NA", isolate="NA")


def feature(kind="source", **values):
    node = ET.Element("GBFeature")
    ET.SubElement(node, "GBFeature_key").text = kind
    for name, value in values.items():
        q = ET.SubElement(node, "GBQualifier")
        ET.SubElement(q, "GBQualifier_name").text = name
        ET.SubElement(q, "GBQualifier_value").text = value
    return ET.tostring(node, encoding="unicode")


def test_capture_during_collection_includes_held_samples(repo, tmp_path):
    folder = tmp_path / "download"
    source = feature(host="human", collection_date="Oct-2008", geo_loc_name="France: Lyon", isolate="Sample 1")
    legacy = feature(host="Homo sapiens", collection_date="1998", country="USA: New York")
    client = Client({"XY000001.1": source + PARTIAL, "XY000002.2": legacy})
    info = collect(repo, ["alpha"], folder, client=client)
    expected = {
        "XY000001.1": dict(source_host="human", collection_date="Oct-2008", country="France", isolate="Sample 1"),
        "XY000002.2": dict(source_host="Homo sapiens", collection_date="1998", country="USA", isolate="NA"),
    }
    assert client.requests == 1
    assert info["files"][GENUS]["hosts"] == {"XY000002.2": "Homo_sapiens"}
    assert info["files"][GENUS]["samples"] == read_samples(folder) == expected
    assert read_samples(folder, "Other") == {}
    assert "Lyon" not in (folder / "snapshot.json").read_text()
    raw, _, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    del raw["files"][GENUS]["samples"]["XY000001.1"]
    (folder / "snapshot.json").write_text(json.dumps(raw))
    with pytest.raises(ValueError, match="Sample metadata"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    del raw["files"][GENUS]["samples"]
    (folder / "snapshot.json").write_text(json.dumps(raw))
    assert read_samples(folder) == {}
    load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


def test_partial_dates_and_conflicts():
    one = feature(host="human", country="Canada: Quebec", collection_date="1990/1991")
    two = feature(host="mouse", country="Canada: Alberta", collection_date="1990/1991")
    assert parse_sample(ET.fromstring(f"<GBSeq>{one}{two}</GBSeq>")) == dict(
        source_host="NA", country="Canada", collection_date="1990/1991", isolate="NA"
    )
    data = feature("misc_feature", host="human", collection_date="2012", country="France")
    rec = ET.fromstring(f"<GBSeq><GBSeq_update-date>2026</GBSeq_update-date>{data}</GBSeq>")
    assert parse_sample(rec) == EMPTY


@pytest.mark.parametrize("bad", ["missing: human-identifiable", "restricted access", "not collected",
                                 "N/A", "unknown", "", "<b>x</b>", "x\ny", "X" * 257])
def test_masked_or_unsafe_source_fields(bad):
    f = feature(host=bad, collection_date=bad, geo_loc_name=bad, country="Switzerland", isolate=bad)
    assert parse_sample(ET.fromstring(f"<GBSeq>{f}</GBSeq>")) == EMPTY


def test_isolate_only_uses_consistent_source_qualifiers():
    other = feature("misc_feature", isolate="Gene label") + feature(strain="Strain 1")
    src = feature(isolate="  A/B 1998:123  ")
    assert parse_sample(ET.fromstring(f"<GBSeq>{other}</GBSeq>"))["isolate"] == "NA"
    assert parse_sample(ET.fromstring(f"<GBSeq>{other}{src}{src}</GBSeq>"))["isolate"] == "A/B 1998:123"
    second = feature(isolate="B 234")
    assert parse_sample(ET.fromstring(f"<GBSeq>{src}{second}</GBSeq>"))["isolate"] == "NA"


def test_legacy_fetch_signature():
    client = Client({"XY100001.2": feature(host="Homo sapiens")})
    _, hosts = fetch(client, ["XY100001.2"])
    assert hosts == {"XY100001.2": "Homo_sapiens"}


@pytest.mark.parametrize("mapping", [None, [], {"XX1234": None}, {"../ZZ": EMPTY}, {"XY1.1.2": EMPTY},
                                    {"XY1": {}}, {"XY1": dict(EMPTY, country="UK: London")},
                                    {"XY1": dict(EMPTY, source_host="")}, {"XY1": dict(EMPTY, source_host=1)},
                                    {"XY1": dict(EMPTY, collection_date="2000\n")}])
def test_sample_validation(mapping):
    with pytest.raises(ValueError):
        validate_samples(mapping)


def test_merge_samples(tmp_path):
    assert read_samples(None) == read_samples(tmp_path) == {}
    files = {"A": {"samples": {"XY1.1": EMPTY}}, "B": {"samples": {"NC_123456": EMPTY}}}
    path = tmp_path / "snapshot.json"
    path.write_text(json.dumps(dict(files=files)))
    assert read_samples(tmp_path) == {"XY1.1": EMPTY, "NC_123456": EMPTY}
    files["A"]["samples"]["NC_123456"] = dict(EMPTY, country="Italy")
    path.write_text(json.dumps(dict(files=files)))
    with pytest.raises(ValueError, match="Conflicting sample metadata"):
        read_samples(tmp_path)
