import json
import sys
from xml.etree import ElementTree

import pytest

from scanellome_db import specimen_store as store


A, B, C = "XY100001.1", "XY100001.2", "XY100002.1"


def record(key, sample="plasma"):
    return f"""<GBSeq><GBSeq_accession-version>{key}</GBSeq_accession-version>
        <GBSeq_feature-table><GBFeature><GBFeature_key>source</GBFeature_key>
        <GBFeature_quals><GBQualifier><GBQualifier_name>isolation_source</GBQualifier_name>
        <GBQualifier_value>{sample}</GBQualifier_value></GBQualifier></GBFeature_quals>
        </GBFeature></GBSeq_feature-table><GBSeq_sequence>not-for-storage</GBSeq_sequence>
        <GBSeq_references><GBReference><GBReference_title>Direct Submission</GBReference_title>
        <GBReference_journal>Submitted (02-MAY-2026) private-address</GBReference_journal>
        </GBReference></GBSeq_references></GBSeq>"""


class Fetch:
    def __init__(self, *replies):
        self.replies = iter(replies)
        self.calls = []

    def request(self, endpoint, **kwargs):
        self.calls.append(kwargs.pop("id"))
        assert endpoint == "efetch.fcgi"
        assert kwargs == dict(db="nuccore", rettype="gb", retmode="xml")
        reply = next(self.replies)
        if isinstance(reply, Exception):
            raise reply
        return "<GBSet>" + reply + "</GBSet>"


def test_inventory_and_versioned_resume(tmp_path):
    config = tmp_path / "config"
    config.mkdir()
    original = "accession\taccession_version\tcollection_date\tcountry\tisolate\nXY100001\t" + A + "\tNA\tNA\tNA\n"
    (config / "sample_metadata.tsv").write_text(original)
    (config / "unclassified_sources.tsv").write_text("accession_version\tstudy_label\n" + C + "\ttest\n")
    for genus, keys in [("Alphatorquevirus", [A, "XY100003"]), ("Unclassified", [B])]:
        folder = tmp_path / "candidates" / genus
        folder.mkdir(parents=True)
        (folder / "samples.json").write_text(json.dumps(dict.fromkeys(keys, {})))
    assert store.inventory(tmp_path) == {A, B, C}
    assert store.backfill(tmp_path) == 0 and not (tmp_path / store.TABLE).exists()
    client = Fetch(record(B) + record(A), record(C))
    assert store.backfill(tmp_path, client, limit=2) == 0
    assert store.backfill(tmp_path, client) == 0
    assert store.backfill(tmp_path, client) == 0
    assert client.calls == [A + "," + B, C]
    rows = store.read_specimens(tmp_path)
    assert list(rows) == [A, B, C]
    assert rows[A]["references"][0]["submission_date"] == "2026-05-02"
    assert rows[A]["sample_type"] == "Plasma"
    raw = (tmp_path / store.TABLE).read_text()
    assert "not-for-storage" not in raw and "private-address" not in raw
    assert store.decode_specimens(raw) == rows
    assert (config / "sample_metadata.tsv").read_text() == original


def test_resume_after_timeout_and_keep_existing_on_missing_refresh(tmp_path, monkeypatch):
    monkeypatch.setattr(store, "BATCH", 1)
    client = Fetch(record(A), RuntimeError("timeout"), record(B), "", record(B, "blood"))
    with pytest.raises(RuntimeError, match="timeout"):
        store.backfill(tmp_path, client, accessions=[A, B])
    assert list(store.read_specimens(tmp_path)) == [A]
    assert store.backfill(tmp_path, client, accessions=[A, B]) == 0
    assert store.backfill(tmp_path, client, accessions=[A, B], refresh=True, limit=1) == 3
    assert client.calls == [A, B, B, A, B]
    saved = store.read_specimens(tmp_path)
    assert saved[A]["sample_type"] == "Plasma" and saved[B]["sample_type"] == "Blood"


def test_isolates_bad_id_and_preserves_partial_results(tmp_path):
    error = RuntimeError("NCBI request failed - HTTP 400")
    client = Fetch(error, error, record(B) + record(C).replace(">source<", ">gene<"))
    assert store.backfill(tmp_path, client, accessions=[B, A, C, B]) == 3
    assert client.calls == [",".join((A, B, C)), A, B + "," + C]
    assert list(store.read_specimens(tmp_path)) == [B]


@pytest.mark.parametrize("reply", [
    record(A) + record(A), record(B), "<ERROR>failed</ERROR>", "<GBSeq>",
    record(A).replace("<GBSeq>", "<GBSeq><GBSeq_primary-accession>XY999999</GBSeq_primary-accession>"),
])
def test_invalid_batch_never_overwrites(tmp_path, reply):
    store.backfill(tmp_path, Fetch(record(A)), accessions=[A])
    path = tmp_path / store.TABLE
    raw = path.read_bytes()
    with pytest.raises((ValueError, ElementTree.ParseError)):
        store.backfill(tmp_path, Fetch(reply), accessions=[A], refresh=True)
    assert path.read_bytes() == raw


def test_bad_inputs_do_not_corrupt_store(tmp_path):
    with pytest.raises(ValueError, match="versioned"):
        store.backfill(tmp_path, Fetch(), accessions=["XY100001"])
    store.backfill(tmp_path, Fetch(record(A)), accessions=[A])
    path = tmp_path / store.TABLE
    raw = path.read_bytes()
    path.write_bytes(raw + raw)
    with pytest.raises(ValueError, match="duplicate"):
        store.backfill(tmp_path, Fetch(), accessions=[B])
    assert path.read_bytes() == raw + raw
    with pytest.raises(ValueError):
        store.decode_specimens(b'{"accession_version":"XY100001.1","sequence":"forbidden"}')
    path.unlink()
    path.symlink_to("elsewhere")
    with pytest.raises(ValueError, match="link"):
        store.backfill(tmp_path, Fetch(), accessions=[A])


def test_check_does_not_require_email_or_network(tmp_path, monkeypatch):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.setattr(sys, "argv", ["specimen_store", "--accession", A, "--root", str(tmp_path), "--check"])
    assert store.main() == 0 and not (tmp_path / "config").exists()


def test_bounded_refresh_skips_fresh_rows_and_resumes(tmp_path):
    folder = tmp_path / "candidates" / "Unclassified"
    folder.mkdir(parents=True)
    (folder / "samples.json").write_text(json.dumps(dict.fromkeys([A, B, C], {})))
    store.backfill(tmp_path, Fetch(record(A) + record(B) + record(C)))
    rows = store.read_specimens(tmp_path)
    rows[A]["fetched_on"] = "2021-01-02"
    rows[B]["fetched_on"] = "2021-01-01"
    (tmp_path / store.TABLE).write_bytes(b"".join(store._line(r) for r in rows.values()))
    client = Fetch(record(B), record(A))
    for _ in range(3):
        assert store.backfill(tmp_path, client, limit=1, refresh=True) == 0
    assert client.calls == [B, A]
