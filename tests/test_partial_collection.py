"""Exercise GenBank annotation screening offline, including snapshot replay."""

import csv
from unittest.mock import patch

import pytest

from scanellome_db.acquisition import collect, load_snapshot
from scanellome_db.application import apply_run
from scanellome_db.config import GENERA
from scanellome_db.core import digest, read_fasta
from scanellome_db.pipeline import review
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import migrate_bytes, parse


GENUS = GENERA["alpha"]
COMPLETE = """<GBFeature>
  <GBFeature_key>CDS</GBFeature_key>
  <GBFeature_location>1..6</GBFeature_location>
  <GBFeature_quals><GBQualifier>
    <GBQualifier_name>product</GBQualifier_name>
    <GBQualifier_value>ORF1 protein</GBQualifier_value>
  </GBQualifier></GBFeature_quals>
</GBFeature>"""
PARTIAL = COMPLETE.replace("1..6", "&lt;1..6").replace(
    "</GBFeature>", '<GBFeature_partial5 value="true"/></GBFeature>'
)
BLOCKED = {"XY000001.1": PARTIAL, "XY000002.1": PARTIAL + COMPLETE}
EXPECTED = [
    (GENUS, "XY000001.1", "excluded", "partial_orf1_5prime"),
    (GENUS, "XY000002.1", "review", "conflicting_orf1_annotations"),
]


class Client:
    def __init__(self, features):
        self.features = features
        self.requests = 0

    def search(self, genus, term):
        ids = [] if "gbdiv_" in term else list(self.features)
        return ids, {"query_translation": term, "count": len(ids)}

    def request(self, endpoint, **params):
        self.requests += 1
        assert endpoint == "efetch.fcgi"
        assert params["retmode"] == "xml"
        records = "".join(
            f"""<GBSeq>
              <GBSeq_accession-version>{key}</GBSeq_accession-version>
              <GBSeq_length>6</GBSeq_length><GBSeq_sequence>acgtac</GBSeq_sequence>
              <GBSeq_division>VRL</GBSeq_division>
              <GBSeq_feature-table>{self.features[key]}</GBSeq_feature-table>
            </GBSeq>"""
            for key in params["id"].split(",")
        )
        return f"<GBSet>{records}</GBSet>"


def test_collect_separates_partial_and_conflicting_annotations(repo, tmp_path):
    client = Client({**BLOCKED, "XY000003.1": COMPLETE, "XY000004.1": ""})
    folder = tmp_path / "input"
    info = collect(repo, ["alpha"], folder, client=client)
    assert client.requests == 1
    assert info["files"][GENUS]["count"] == 2
    active = read_fasta(folder / f"{GENUS}.fasta")
    assert [key for key, _ in active] == ["XY000003.1", "XY000004.1"]
    held = read_fasta(folder / f"{GENUS}.quarantine.fasta")
    assert {key for key, _ in held} == set(BLOCKED)
    report = folder / "genbank_orf1.tsv"
    assert digest(report) == info["genbank_orf1_sha256"]
    with report.open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert len(rows) == len(client.features)
    assert {row["accession"] for row in rows} == set(client.features)
    assert any("<1..6" in row["locations"] for row in rows)
    with (folder / "selection.tsv").open(newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        next(reader)
        assert sorted(map(tuple, reader)) == EXPECTED
    _, work, ledger = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert work == {GENUS: active}
    assert sorted(ledger) == EXPECTED


def test_partial_decisions_applied_once_without_extraction(repo, tmp_path):
    registry = repo.src / "accessions.tsv"
    before = migrate_bytes(repo.root)
    registry.write_bytes(before)
    folder, run = tmp_path / "input", tmp_path / "run"
    collect(repo, ["alpha"], folder, client=Client(BLOCKED))
    with patch("scanellome_db.pipeline.extract_orfs") as extract:
        info = review(repo, folder, run, threads=1)
        extract.assert_not_called()
    assert info["candidates"] == 0
    assert registry.read_bytes() == before
    assert apply_run(repo, run)["applied_sequences"] == 0
    entries = parse(registry.read_bytes())
    for _, key, status, reason in EXPECTED:
        row = entries[key.split(".")[0]]
        assert (row.status, row.reason, row.in_database) == (status, reason, False)
    _, work, ledger = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert work == {GENUS: []}
    assert sorted(ledger) == EXPECTED


@pytest.mark.parametrize("name", ["genbank_orf1.tsv", f"{GENUS}.quarantine.fasta"])
def test_snapshot_rejects_changed_annotation_files(repo, tmp_path, name):
    folder = tmp_path / "input"
    collect(repo, ["alpha"], folder, client=Client(BLOCKED))
    with (folder / name).open("ab") as stream:
        stream.write(b"\n")
    with pytest.raises(ValueError):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


def test_check_only_never_fetches_annotations(repo, tmp_path):
    client = Client(BLOCKED)
    folder = tmp_path / "input"
    info = collect(repo, ["alpha"], folder, client=client, check_only=True)
    assert info["status"] == "checked"
    assert client.requests == 0
    assert not (folder / "genbank_orf1.tsv").exists()
    with pytest.raises(ValueError):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
