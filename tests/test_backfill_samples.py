from xml.etree import ElementTree

import pytest

from scanellome_db import backfill_samples as samples


def fasta(root, name, *ids):
    path = root / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f">{key},HOST=Kept_host\nAAA\n" for key in ids))
    return path


def source(key, values=""):
    return (f"<GBSeq><GBSeq_accession-version>{key}</GBSeq_accession-version>"
            f"<GBFeature><GBFeature_key>source</GBFeature_key>{values}</GBFeature></GBSeq>")


def qualifier(name, text):
    return (f"<GBQualifier><GBQualifier_name>{name}</GBQualifier_name>"
            f"<GBQualifier_value>{text}</GBQualifier_value></GBQualifier>")


class Client:
    def __init__(self, responses):
        self.calls = []
        self.responses = iter(responses)

    def request(self, endpoint, **params):
        assert endpoint == "efetch.fcgi" and params["db"] == "nuccore"
        self.calls.append(params["id"])
        result = next(self.responses)
        if isinstance(result, Exception):
            raise result
        return "<GBSet>" + result + "</GBSet>"


def test_local_and_live(tmp_path):
    original = fasta(tmp_path, "src/db_A/B/XY100001.fasta", "XY100001", "TTV5-XY100003")
    before = original.read_bytes()
    fasta(tmp_path, "candidates/A/all_sequences.fasta", "XY100001.3")
    fasta(tmp_path, "candidates/A/representatives.fasta", "XY100002")
    fasta(tmp_path, "FASTA/Alpha_2026.9.fasta", "XY100099")
    fasta(tmp_path, "FASTA/Alpha_2026.10.fasta", "XY100001", "XY100003")
    assert samples.backfill(tmp_path) == 0
    assert not (tmp_path / "config").exists()
    data = (source("XY100002.2", qualifier("country", "France: Toulouse")) +
            source("XY100003.1") +
            source("XY100001.3", qualifier("host", "New host") + qualifier("collection_date", "Oct-2024")
                   + qualifier("geo_loc_name", "Switzerland: Geneva") + qualifier("isolate", "Geneva 1")))
    client = Client([data])
    assert samples.backfill(tmp_path, client) == 0
    assert client.calls == ["XY100001.3,XY100002,XY100003"]
    table = tmp_path / samples.TABLE
    snapshot = table.read_bytes()
    assert snapshot == (b"accession\taccession_version\tcollection_date\tcountry\tisolate\n"
                        b"XY100001\tXY100001.3\tOct-2024\tSwitzerland\tGeneva 1\n"
                        b"XY100002\tXY100002.2\tNA\tFrance\tNA\n"
                        b"XY100003\tXY100003.1\tNA\tNA\tNA\n")
    assert samples.backfill(tmp_path, client) == 0
    assert len(client.calls) == 1
    assert original.read_bytes() == before
    assert table.read_bytes() == snapshot


def test_resume_after_network_failure(tmp_path, monkeypatch):
    monkeypatch.setattr(samples, "BATCH", 1)
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001", "XY100002")
    client = Client([source("XY100001.1"), RuntimeError("timeout"), source("XY100002.1")])
    with pytest.raises(RuntimeError, match="timeout"):
        samples.backfill(tmp_path, client)
    assert set(samples.read_table(tmp_path)) == {"XY100001"}
    assert samples.backfill(tmp_path, client) == 0
    assert client.calls == ["XY100001", "XY100002", "XY100002"]
    assert len(samples.read_table(tmp_path)) == 2


def test_resumable_isolate_migration(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(samples, "BATCH", 1)
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001", "XY100002")
    table = tmp_path / samples.TABLE
    table.parent.mkdir()
    legacy = ("accession\taccession_version\tcollection_date\tcountry\n"
              "XY100001\tXY100001.2\tOct-2018\tCanada\n"
              "XY100002\tXY100002.3\tNA\tFrance\n"
              "XY100003\tXY100003.1\t2001\tNA\n")
    table.write_text(legacy)
    assert samples.backfill(tmp_path) == 0
    assert "3 pending" in capsys.readouterr().out
    assert table.read_text() == legacy
    client = Client([source("XY100001.2", qualifier("country", "Italy")), RuntimeError("timeout"),
                     source("XY100002.3", qualifier("collection_date", "2025") + qualifier("isolate", "ID: 4")),
                     source("XY100003.1", qualifier("isolate", "Archived"))])
    with pytest.raises(RuntimeError, match="timeout"):
        samples.backfill(tmp_path, client)
    interim = samples.read_table(tmp_path)
    assert interim["XY100001"]["isolate"] == "NA"
    assert "isolate" not in interim["XY100002"]
    assert samples.backfill(tmp_path, client) == 0
    assert samples.backfill(tmp_path, client) == 0
    assert client.calls == ["XY100001.2", "XY100002.3", "XY100002.3", "XY100003.1"]
    rows = table.read_text().splitlines()
    assert [row.rsplit("\t", 1)[0] for row in rows] == legacy.splitlines()
    assert [row.rsplit("\t", 1)[1] for row in rows] == ["isolate", "NA", "ID: 4", "Archived"]


def test_historical_version_mismatch(tmp_path, capsys):
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001.2")
    table = tmp_path / samples.TABLE
    table.parent.mkdir()
    table.write_text("accession\taccession_version\tcollection_date\tcountry\nXY100001\tXY100001.1\t2015\tUSA\n")
    before = table.read_bytes()
    assert samples.backfill(tmp_path, Client([])) == 1
    assert "local version differs" in capsys.readouterr().err
    assert table.read_bytes() == before
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001")
    with pytest.raises(ValueError, match="Unexpected or duplicate"):
        samples.backfill(tmp_path, Client([source("XY100001.2", qualifier("isolate", "different"))]))
    assert table.read_bytes() == before


def test_partial_results_and_invalid_headers(tmp_path, capsys):
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001", "XY100002", "XY100003.1", "XY100003.2", "bad-id")
    client = Client([source("XY100001.1"), source("XY100002.2")])
    assert samples.backfill(tmp_path, client) == 1
    assert set(samples.read_table(tmp_path)) == {"XY100001"}
    warnings = capsys.readouterr().err
    assert "XY100003" in warnings and "Invalid accession" in warnings and "Retry XY100002" in warnings
    assert samples.backfill(tmp_path, client) == 1
    assert client.calls == ["XY100001,XY100002", "XY100002"]


@pytest.mark.parametrize("response", [source("XY100009.2"), source("XY100001.2"), source("XY100001.1") * 2,
                                      "<ERROR>failed</ERROR>", "<GBSeq>"])
def test_unexpected_records_do_not_commit(tmp_path, response):
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001.1")
    with pytest.raises((ValueError, ElementTree.ParseError)):
        samples.backfill(tmp_path, Client([response]))
    assert not (tmp_path / samples.TABLE).exists()


def test_missing_source_not_identified_as_missing_metadata(tmp_path):
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001")
    data = "<GBSeq><GBSeq_accession-version>XY100001.3</GBSeq_accession-version></GBSeq>"
    assert samples.backfill(tmp_path, Client([data])) == 1
    assert not samples.read_table(tmp_path)


def test_invalid_local_table_stays_intact(tmp_path):
    fasta(tmp_path, "src/db_A/B/s.fasta", "XY100001")
    table = tmp_path / samples.TABLE
    table.parent.mkdir()
    table.write_text("\t".join(samples.COLUMNS) + "\nXY100001\tXY100002.3\tNA\tNA\n")
    before = table.read_bytes()
    with pytest.raises(ValueError, match="Invalid or duplicate"):
        samples.backfill(tmp_path, Client([]))
    assert table.read_bytes() == before
