"""Offline tests of the family inventory used by a candidate update."""
import csv
import json

import pytest

from scanellome_db.acquisition import collect, import_fasta, load_snapshot
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.core import digest, read_fasta
from scanellome_db.ncbi import query_for
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import Entry, encode, migrate_bytes, parse
from test_discovery_2026_2 import genbank
from test_no_hit_retry import KEY, PENDING, ledger
from test_partial_collection import PARTIAL


BETA = GENERA["beta"]


def record(key, host=None, *, genus=None, partial=False, contig=False):
    xml = genbank(key, lineage=genus or "unclassified Anelloviridae", hosts=(host,) if host else ())
    if contig:
        xml = xml.replace("<GBSeq_sequence>agctnr</GBSeq_sequence>", "<GBSeq_contig>join</GBSeq_contig>")
    return xml.split("<GBFeature>\n          <GBFeature_key>CDS")[0] + (
        PARTIAL if partial else "") + "</GBSeq_feature-table></GBSeq>"


class Client:
    def __init__(self, rows, *, beta=(), legacy=(), excluded=()):
        self.rows = rows
        self.beta, self.legacy, self.excluded = list(beta), list(legacy), list(excluded)
        self.fetched = []
        self.queries = []

    def search(self, genus, term):
        self.queries.append(term)
        if "gbdiv_pat" in term:
            ids = [] if "[ACCN]" in term else self.excluded
        elif "gbdiv_syn" in term:
            ids = []
        elif "[ACCN]" in term:
            ids = [key for key in self.rows if key.split(".")[0] + "[ACCN]" in term]
        elif genus == BETA:
            ids = self.beta
        elif "[All Fields]" in term:
            ids = self.legacy
        else:
            ids = list(self.rows)
        return ids, dict(count=len(ids), query_translation=term)

    def request(self, endpoint, **params):
        assert endpoint == "efetch.fcgi" and params["db"] == "nuccore"
        keys = params["id"].split(",")
        self.fetched.extend(keys)
        return "<GBSet>" + "".join(self.rows[key] for key in keys) + "</GBSet>"


def test_check_broadens_search_without_fetch(repo, tmp_path):
    client = Client({"AA123456.1": None})
    summary = collect(repo, ["beta", "unclassified"], tmp_path / "check",
                      client=client, family_survey=True, check_only=True)
    assert summary["status"] == "checked" and not client.fetched
    assert all("[All Fields]" not in q for q in client.queries)
    assert "1500:5000[SLEN]" in query_for(BETA, family_survey=True)
    assert "1800:5000[SLEN]" in query_for(BETA)
    assert "Anelloviridae" in query_for(UNCLASSIFIED, family_survey=True)
    assert "[All Fields]" in query_for(UNCLASSIFIED)
    assert not (tmp_path / "check/family_survey.tsv").exists()


def test_host_decisions_preserve_queues_and_do_not_update_registry(repo, tmp_path):
    entries = parse(migrate_bytes(repo.root))
    entries[KEY] = PENDING
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    ledger(repo, UNCLASSIFIED, [KEY])
    original = repo.history.read_bytes()
    (repo.fasta / "legacy.fasta").write_text(">AX999999\nACGT\n")
    client = Client({
        "AX999999.2": None, "AX999998.2": None, "AC000000.2": None,
        KEY + ".1": record(KEY + ".1"),
        "AA123450.1": record("AA123450.1", "human"),
        "AA123451.1": record("AA123451.1", "Sus scrofa"),
        "AA123452.2": record("AA123452.2"),
        "AA123453.1": record("AA123453.1", None),
        "AA123454.1": record("AA123454.1", "chimpanzee", genus=BETA),
        "AA123455.1": record("AA123455.1", "Indri indri", genus=BETA, partial=True),
        "AA123456.1": record("AA123456.1", "human", genus="Othernamedvirus"),
        "AA123457.1": record("AA123457.1", "human", contig=True),
        "MF187212.1": record("MF187212.1", "Indri indri", genus="Chitorquevirus"),
    }, beta=["AA123454.1", "AA123455.1"], legacy=["AA123453.1", "AA123451.1"],
       excluded=["AX999998.2"])
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified", "beta"], folder, client=client, family_survey=True)
    assert len(client.fetched) == len(set(client.fetched)) == 10
    assert not set(client.fetched) & {"AX999999.2", "AX999998.2", "AC000000.2"}
    assert info["family_counts"] == {"NAMED": 2, "PENDING": 5, "KEEP": 1, "LEGACY": 1, "RETRY": 1}
    assert info["retry_no_hit"] == {KEY: UNCLASSIFIED}
    with (folder / "family_survey.tsv").open() as stream:
        rows = {r["accession"]: r for r in csv.DictReader(stream, delimiter="\t")}
    assert rows["MF187212.1"]["reason"] == "catalogue_review:Chitorquevirus"
    assert rows["AA123452.2"]["reason"] == "unresolved_taxonomy"
    assert rows["AA123451.1"]["decision"] == "PENDING"
    assert rows["AA123456.1"]["reason"] == "external_taxonomy"
    assert rows["AA123457.1"]["reason"] == "missing_sequence"
    assert info["files"][BETA]["minimum_by_accession"] == {"AA123454": 1800, "AA123455": 1500}
    assert info["files"][UNCLASSIFIED]["minimum_by_accession"] == {
        KEY: 1500, "AA123450": 1500, "AA123453": 1500}
    assert info["files"][BETA]["hosts"]["AA123454.1"] == "Pan_troglodytes"
    assert info["files"][UNCLASSIFIED]["hosts"]["AA123453.1"] == ""
    _, work, decisions = load_snapshot(repo, folder, CurationPolicy.load(repo.curation), reassess_partial=True)
    assert {row[0] for row in work[BETA]} == {"AA123454.1", "AA123455.1"}
    assert work[UNCLASSIFIED] == read_fasta(folder / "Unclassified.fasta")
    assert {key for g, key, status, why in decisions if status == "skipped" and why.startswith("survey_pending:")} == {
        "AA123451.1", "AA123452.2", "AA123456.1", "AA123457.1", "MF187212.1"}
    assert original == repo.history.read_bytes()


@pytest.mark.parametrize("fault", ["audit", "changed_minimum", "missing_flag"])
def test_replay_checks_family_evidence(repo, tmp_path, fault):
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified"], folder,
                   client=Client({"AA123456.1": record("AA123456.1", "human")}), family_survey=True)
    if fault == "audit":
        (folder / "family_survey.tsv").write_text("")
    elif fault == "changed_minimum":
        info["files"][UNCLASSIFIED]["minimum_by_accession"]["AA123456"] = 1800
    else:
        del info["family_survey"]
    (folder / "snapshot.json").write_text(json.dumps(info))
    with pytest.raises(ValueError, match="family survey"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


def test_an_offline_import_cannot_supply_unverified_host_minima(repo, tmp_path):
    folder = tmp_path / "local"
    path = tmp_path / "input.fasta"
    path.write_text(">AA000001\nACGT\n")
    info = import_fasta(repo, BETA, path, folder, orf1=True)
    info["files"][BETA]["minimum_by_accession"] = {"AA000001": 1500}
    (folder / "snapshot.json").write_text(json.dumps(info))
    with pytest.raises(ValueError, match="family survey"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


@pytest.mark.parametrize("check_only", [False, True])
def test_history_audit_keeps_old_records_out_of_processing(repo, tmp_path, check_only):
    entries = parse(migrate_bytes(repo.root))
    entries["AA111111"] = Entry("history_only", "unknown", False, True, "legacy")
    entries["AA222222"] = Entry("history_only", "not_in_release", False, True, "curation")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    original = repo.history.read_bytes()
    (repo.fasta / "old.fasta").write_text(">AA111111.1\nACGT\n")
    candidate = repo.root / "candidates" / BETA
    candidate.mkdir(parents=True)
    (candidate / "representatives.fasta").write_text(">AA111111\nACGT\n")
    client = Client({"AA111111.3": None}, beta=["AA111111.3"])
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified", "beta"], folder, client=client,
                   family_survey=True, check_only=check_only)
    assert not client.fetched
    assert info["history_only_counts"] == {"total": 2, "matched": 1, "in_reference_files": 1}
    path = folder / "history_only.tsv"
    assert info["history_only_sha256"] == digest(path)
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert rows == [
        dict(accession="AA111111", reason="unknown", source="legacy",
             matched_searches=f"{BETA},{UNCLASSIFIED}",
             reference_files=f"FASTA/old.fasta,candidates/{BETA}/representatives.fasta"),
        dict(accession="AA222222", reason="not_in_release", source="curation",
             matched_searches="", reference_files=""),
    ]
    if not check_only:
        _, work, decisions = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
        assert not any(work.values())
        assert set(decisions) == {(g, "AA111111.3", "skipped", "history_only")
                                 for g in (BETA, UNCLASSIFIED)}
    assert original == repo.history.read_bytes()


@pytest.mark.parametrize("fault", ["missing", "changed", "symlink", "no_digest", "counts", "matched"])
def test_replay_verifies_history_audit(repo, tmp_path, fault):
    entries = parse(migrate_bytes(repo.root))
    entries["AA111111"] = Entry("history_only", "unknown", False, True, "legacy")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified"], folder, client=Client({"AA111111.1": None}),
                   family_survey=True)
    path = folder / "history_only.tsv"
    if fault == "missing":
        path.unlink()
    elif fault == "changed":
        path.write_text(path.read_text().replace("unknown", "changed"))
    elif fault == "symlink":
        path.rename(tmp_path / "other")
        path.symlink_to(tmp_path / "other")
    elif fault == "no_digest":
        del info["history_only_sha256"]
    elif fault == "counts":
        info["history_only_counts"]["matched"] = 0
    else:
        path.write_text(path.read_text().replace(UNCLASSIFIED, BETA))
        info["history_only_sha256"] = digest(path)
    (folder / "snapshot.json").write_text(json.dumps(info))
    with pytest.raises(ValueError, match=r"history_only\.tsv"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
