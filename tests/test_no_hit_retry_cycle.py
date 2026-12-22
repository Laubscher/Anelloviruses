"""Exercise repeat acquisition using offline, deterministic search and classifier fixtures."""

import csv
import json

import pytest

from scanellome_db import acquisition, pipeline, representatives
from scanellome_db.candidate_cycle import _persist_unclassified, candidate_cycle
from scanellome_db.candidate_state import load_candidate, review_key
from scanellome_db.config import UNCLASSIFIED
from scanellome_db.core import write_fasta
from scanellome_db.no_hit import review_sequences
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import Entry, encode, parse
from test_no_hit_review import ACC, GENUS, KEY, QUERY, no_hit_repo, review


REFERENCE = GENUS + "-homin1"


def retry(repo, folder, monkeypatch, *, outcome="no_hit", sequence=QUERY):
    class Client:
        def search(self, genus, term):
            ids = [ACC + ".1"] if "[PROP]" not in term or (
                outcome == "patent" and "gbdiv_pat" in term) else []
            return ids, {"count": len(ids), "query_translation": term}

    def fetch(client, ids, *, annotations, samples):
        for key in ids:
            samples[key] = dict(source_host="NA", country="NA", collection_date="NA")
            annotations[key] = (("excluded", "partial_orf1_5prime", "") if outcome == "partial"
                                else ("eligible", "no_orf1_annotation", ""))
        return {key: "AAA" + sequence + "AAA" for key in ids}, {key: "Homo_sapiens" for key in ids}

    def extract(rows, src, output, threads):
        results = [(ACC, sequence)]
        write_fasta(output / "ORF1_candidates.fasta", results)
        return results, []

    def classify(self, acc, seq, genus):
        if outcome == "no_hit":
            return {}, None, "no_hit", [], []
        hit = (92, "AC000000", 92, 100)
        if outcome == "multiple_species":
            return {REFERENCE: hit, GENUS + "-homin2": hit}, None, "multiple_species", [], []
        return {REFERENCE: hit}, REFERENCE, "single_species", [], []

    monkeypatch.setattr(acquisition, "fetch", fetch)
    monkeypatch.setattr(pipeline, "extract_orfs", extract)
    monkeypatch.setattr(pipeline.Classifier, "decide", classify)
    snapshot = folder / "input"
    info = acquisition.collect(repo, [GENUS], snapshot, client=Client())
    assert info["retry_no_hit"] == {ACC: GENUS}
    cycle = candidate_cycle(repo, [GENUS], folder / "cycle", input=snapshot, threads=1)
    assert cycle["status"] == "ready", cycle
    return load_candidate(repo, GENUS)


def rows(bundle):
    return json.loads(bundle["files"]["review.json"])["records"]


def test_repeat_no_hit_is_visible_and_idempotent(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    first = retry(repo, tmp_path / "one", monkeypatch)
    second = retry(repo, tmp_path / "two", monkeypatch)
    assert first["state_sha256"] == second["state_sha256"]
    assert len(rows(second)) == second["state"]["counts"]["open_review"] == 2
    assert review_sequences(GENUS, second, []) == {ACC: QUERY}
    assert CurationPolicy.load(repo.curation).retry_no_hit == {ACC: GENUS}
    review(repo, tmp_path / "exclude", "exclude")
    assert not CurationPolicy.load(repo.curation).retry_no_hit
    assert not review_sequences(GENUS, load_candidate(repo, GENUS), [])


def test_changed_no_hit_updates_only_the_active_tips(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    revised = QUERY[:-6] + "CAGTAA"
    bundle = retry(repo, tmp_path / "changed", monkeypatch, sequence=revised)
    assert rows(bundle)[KEY]["status"] == "superseded"
    assert bundle["state"]["counts"]["open_review"] == 2
    assert review_sequences(GENUS, bundle, []) == {ACC: revised}
    back = retry(repo, tmp_path / "back", monkeypatch)
    assert len(rows(back)) == 4 and rows(back)[KEY]["status"] == "open"
    assert rows(back)[review_key(ACC, revised)]["status"] == "superseded"
    assert review_sequences(GENUS, back, []) == {ACC: QUERY}


def test_unambiguous_retry_still_receives_precluster_checks(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    original = representatives.screen

    def flag(stage, *args):
        result = original(stage, *args)
        path = stage / "precluster_review.tsv"
        with path.open(newline="") as stream:
            columns = next(csv.reader(stream, delimiter="\t"))
        with path.open("w", newline="") as stream:
            output = csv.DictWriter(stream, fieldnames=columns, delimiter="\t")
            output.writeheader()
            output.writerow(dict(accession=ACC, status="possible_frameshift", source="candidate"))
        return result

    monkeypatch.setattr(representatives, "screen", flag)
    bundle = retry(repo, tmp_path / "flagged", monkeypatch, outcome="single_species")
    assert parse(repo.history.read_bytes())[ACC].status == "integrated"
    assert rows(bundle)[KEY]["reasons"] == ["terminal_qc:possible_frameshift"]
    assert rows(bundle)[KEY]["status"] == "open"
    assert rows(bundle)[KEY]["prior_holds"][0]["reasons"] == ["no_hit"]
    assert ACC.encode() not in bundle["files"]["all_sequences.fasta"]
    assert ACC.encode() not in bundle["files"]["representatives.fasta"]
    assert not CurationPolicy.load(repo.curation).retry_no_hit


def test_assigned_retry_enters_candidate_once(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    bundle = retry(repo, tmp_path / "assigned", monkeypatch, outcome="single_species")
    assert parse(repo.history.read_bytes())[ACC].status == "integrated"
    assert all(row["status"] == "superseded" for row in rows(bundle).values())
    assert json.loads(bundle["files"]["members.json"])[ACC]["status"] == "eligible"
    assert bundle["files"]["all_sequences.fasta"].count((b">" + ACC.encode() + b",")) == 1
    assert not CurationPolicy.load(repo.curation).retry_no_hit
    assert not review_sequences(GENUS, bundle, [])


def test_partial_retry_is_checked_and_can_be_accepted(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    bundle = retry(repo, tmp_path / "partial", monkeypatch, outcome="partial")
    assert parse(repo.history.read_bytes())[ACC].status == "integrated"
    assert all(row["status"] == "superseded" for row in rows(bundle).values())
    assert not CurationPolicy.load(repo.curation).retry_no_hit


@pytest.mark.parametrize("outcome", ["patent"])
def test_new_exclusion_closes_original_holds(no_hit_repo, tmp_path, monkeypatch, outcome):
    repo = no_hit_repo
    bundle = retry(repo, tmp_path / outcome, monkeypatch, outcome=outcome)
    assert parse(repo.history.read_bytes())[ACC].status == "excluded"
    assert all(row["status"] == "rejected" for row in rows(bundle).values())
    assert not CurationPolicy.load(repo.curation).retry_no_hit
    assert not review_sequences(GENUS, bundle, [])


def test_updated_assignment_replaces_no_hit_and_remains_reviewable(no_hit_repo, tmp_path, monkeypatch):
    repo = no_hit_repo
    monkeypatch.setattr("scanellome_db.candidate_review.run_screen", lambda cases, *args: {
        key: dict(status="incomplete", species=sorted(species)) for key, species in cases.items()})
    bundle = retry(repo, tmp_path / "many", monkeypatch, outcome="multiple_species")
    assert all(row["reasons"] == ["multiple_species"] and row["status"] == "open"
               for row in rows(bundle).values())
    assert "recombination" in rows(bundle)[KEY]
    assert not CurationPolicy.load(repo.curation).retry_no_hit
    review(repo, tmp_path / "exclude", "exclude")
    assert parse(repo.history.read_bytes())[ACC].status == "excluded"


def test_unclassified_retry_closes_when_no_observation_remains(repo):
    obs = dict(accession=ACC, sequence=QUERY, reasons=["no_hit"], origin="a"*64, kind="orf1")
    _persist_unclassified(repo, [obs])
    (repo.src / "accessions.tsv").write_bytes(encode({ACC: Entry("integrated", "assigned", True, True, "apply")}))
    _persist_unclassified(repo, [], retries={ACC})
    path = repo.root / "candidates" / UNCLASSIFIED / "review.json"
    assert json.loads(path.read_bytes())["records"][KEY]["status"] == "superseded"
