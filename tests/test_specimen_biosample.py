import json

import pytest

from scanellome_db import specimen_store as store
from scanellome_db.specimen_biosample import enrich_biosamples


A, B = "SAMN100001", "SAMEA2345"


def row(*links, source="", tissue="", label=""):
    return dict(biosample=list(links), isolation_source=[source] if source else [],
                tissue_type=[tissue] if tissue else [], sample_type=label)


def sample(link, uid, values, extra=""):
    attrs = "".join(f'<Attribute attribute_name="other" harmonized_name="{name}">{value}</Attribute>'
                    for name, value in values)
    return (f'<BioSample id="{uid}" accession="{link}" access="public"><Ids>'
            f'<Id db="BioSample">{link}</Id></Ids><Attributes>{attrs}{extra}</Attributes></BioSample>')


class Fake:
    def __init__(self, records, ids=("21",), gb=None):
        self.calls, self.records, self.ids, self.gb = [], records, ids, gb

    def request(self, endpoint, **kwargs):
        self.calls.append((endpoint, kwargs))
        if kwargs["db"] == "nuccore":
            return self.gb
        assert kwargs["db"] == "biosample"
        if endpoint == "esearch.fcgi":
            return json.dumps({"esearchresult": {"count": str(len(self.ids)), "idlist": self.ids}})
        assert endpoint == "efetch.fcgi" and kwargs["id"] == ",".join(self.ids)
        if isinstance(self.records, Exception):
            raise self.records
        return "<BioSampleSet>" + self.records + "</BioSampleSet>"


def test_exact_public_link_only_filtered_fields_and_batch_cache():
    items = {"a": row(A), "b": row(B), "c": row(A), "d": row(A, B), "e": row(),
             "f": row(A, source="blood", tissue="blood", label="Blood")}
    client = Fake(sample(B, "22", [("host_tissue_sampled", "liver"), ("host_anatomical_part", "liver")])
                  + sample(A, "21", [("host_body_product", "plasma"), ("sample_type", "plasma"),
                                      ("tissue_type", "not collected"), ("disease", "ignored")],
                           '<Attribute attribute_name="author">private</Attribute>'), ids=["21", "22"])
    cache = {}
    assert not enrich_biosamples(items, {}, client, cache)
    assert items["a"] == items["c"] == dict(row(A, label="Plasma"), biosample_source=["plasma"],
                                          biosample_tissue=[])
    assert items["b"]["biosample_tissue"] == ["liver"] and items["b"]["sample_type"] == "Liver"
    assert items["d"] == row(A, B) and items["e"] == row()
    assert "biosample_source" not in items["f"]
    fresh = {"z": row(A)}
    assert not enrich_biosamples(fresh, {}, client, cache)
    assert fresh["z"] == items["a"]
    assert len(client.calls) == 2
    assert client.calls[0][1]["term"] == f'"{B}"[Accession] OR "{A}"[Accession]'


def test_keep_genbank_and_leave_ambiguous_fields_unclassified():
    client = Fake(sample(A, "21", [("isolation_source", "serum")],
                         '<Attribute attribute_name="tissue type">lung</Attribute>'))
    rows = {"1": row(A, source="blood", label="Blood"), "2": row(A)}
    assert not enrich_biosamples(rows, {}, client, {})
    assert rows["1"]["sample_type"] == "Blood" and rows["1"]["isolation_source"] == ["blood"]
    assert rows["2"]["sample_type"] == ""
    assert rows["2"]["biosample_source"] == ["serum"] and rows["2"]["biosample_tissue"] == ["lung"]


@pytest.mark.parametrize("response", [
    sample(B, "21", []), sample(A, "22", []), sample(A, "21", []) * 2,
    sample(A, "21", []).replace("public", "private"),
    sample(A, "21", []).replace(">" + A + "<", ">" + B + "<"),
    "<ERROR>bad</ERROR>", "<BioSample", RuntimeError("network timeout"), "",
])
def test_fail_closed_on_wrong_or_unavailable_biosample(response):
    rows = {"key": row(A)}
    assert enrich_biosamples(rows, {}, Fake(response), {}) == {A}
    assert rows["key"] == row(A)


def test_store_refresh_and_preservation_on_failure(tmp_path):
    key = "AB100001.1"
    gb = (f"<GBSet><GBSeq><GBSeq_accession-version>{key}</GBSeq_accession-version>"
          "<GBFeature><GBFeature_key>source</GBFeature_key></GBFeature><GBSeq_xrefs><GBXref>"
          f"<GBXref_dbname>BioSample</GBXref_dbname><GBXref_id>{A}</GBXref_id>"
          "</GBXref></GBSeq_xrefs></GBSeq></GBSet>")
    client = Fake(sample(A, "21", [("sample_type", "serum"), ("patient", "ignored")]), gb=gb)
    assert store.backfill(tmp_path, client, accessions=[key]) == 0 and len(client.calls) == 1
    assert store.backfill(tmp_path, client, accessions=[key], biosample=True, refresh=True) == 0
    path = tmp_path / store.TABLE
    raw = path.read_bytes()
    assert b"ignored" not in raw and b"<BioSample" not in raw
    assert store.read_specimens(tmp_path)[key]["sample_type"] == "Serum"
    assert store.backfill(tmp_path, client, accessions=[key], refresh=True) == 0
    assert path.read_bytes() == raw
    client.records = RuntimeError("outage")
    assert store.backfill(tmp_path, client, accessions=[key], biosample=True, refresh=True) == 3
    assert path.read_bytes() == raw
    client.gb = gb.replace(A, B)
    assert store.backfill(tmp_path, client, accessions=[key], refresh=True) == 0
    assert store.read_specimens(tmp_path)[key]["sample_type"] == ""


def test_fallback_metadata_requires_one_verified_link_in_storage():
    record = dict(row(A, B), references=[], accession_version="AB100001.1", bioproject=[],
                  biosample_source=["blood"], biosample_tissue=[])
    with pytest.raises(ValueError):
        store.decode_specimens(json.dumps(record))
