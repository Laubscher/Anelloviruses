from copy import deepcopy
import json
import pytest

from scanellome_db import candidate_state as state, group_check
from scanellome_db.candidate_pages import tree_inputs
from scanellome_db.no_hit import review_sequences, review_sets
from test_candidate_pages import GENUS, make_plan, pages, payload
from test_no_hit_tree import ACC as NO_HIT, fixture

ACC = "XY100021"
SEQ = "ATGAAGTAA"


def sample(status="signal"):
    bundle, supplied = fixture()
    files = bundle["files"]
    review = json.loads(files["review.json"])
    for kind, seq in [("download", "AAAA" + SEQ), ("orf1", SEQ)]:
        key = state.observe_review(review, files, accession=ACC, sequence=seq, reasons=["multiple_species"],
                                   kind=kind, origin="test")
    row = review["records"][key]
    row["recombination"] = dict(species=[GENUS + "-homin1", GENUS + "-homin2"],
                                sequence_sha256=row["sequence_sha256"], status=status,
                                p_adjusted_screen="2.5e-4" if status == "signal" else "")
    files["review.json"] = state.json_bytes(review)
    files["review.tsv"] = state.review_table(review)
    bundle["state"].update(review_sha256=state.sha(files["review.json"]), review_tsv_sha256=state.sha(files["review.tsv"]))
    bundle["state"]["counts"]["open_review"] = 4
    files["state.json"] = state.json_bytes(bundle["state"])
    bundle["state_sha256"] = state.sha(files["state.json"])
    return bundle, supplied, key


def add_tips(bundle, supplied):
    records, _ = tree_inputs(GENUS, bundle)
    absent, multiple = review_sets(GENUS, bundle, records)
    data = group_check.canonical_fasta({k: v[0] for k,v in records.items()} | absent | multiple)
    tree = supplied["group_review"]["newick"].replace(
        "XY100002:0.2", f"(XY100002:0.1,{ACC}:0.14,{NO_HIT}:0.18):0.1")
    supplied["group_review"] = dict(input_sha256=group_check.fingerprint(GENUS, data),
                                     tree_sha256=state.sha(tree.encode()), newick=tree)


@pytest.mark.parametrize("status", ["signal", "no_signal", "incomplete"])
def test_pending_tips_are_separate_from_members_and_from_each_other(pages, status):
    bundle, supplied, key = sample(status)
    before = deepcopy(bundle)
    add_tips(bundle, supplied)
    result = make_plan(pages, bundle, supplied)
    whole = payload(result["candidates/alphatorquevirus-whole.html"])["sets"][GENUS.lower()]
    group = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert whole["n"] == 6 and whole["r"] == 3 and whole["preview"]["candidates"] == 4
    assert whole["preview"]["multiple_species_accessions"] == [ACC]
    assert whole["preview"]["no_hit_accessions"] == [NO_HIT]
    assert whole["curation_context"]["cases"][key]["accession"] == ACC
    assert ACC not in whole["curation_context"]["no_hits"]
    assert ACC not in whole["curation_context"]["eligible"]
    assert ACC not in whole["proposed_metadata"] and ACC not in group["newick"]
    assert "Multiple species" not in whole["species"]
    assert whole["json"]["tree"] and '"multiple_species"' in json.dumps(whole["json"]["tree"])
    review = result["candidates/alphatorquevirus/review.html"]
    assert review.count(("?multiple_species=" + ACC).encode()) == 1
    assert review.count(("?no_hit=" + NO_HIT).encode()) == 1
    assert result["candidates/alphatorquevirus/all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    assert before == bundle


def test_old_tree_cannot_claim_new_review_tips(pages):
    bundle, supplied, _ = sample()
    result = make_plan(pages, bundle, supplied)
    assert b"?multiple_species=" not in result["candidates/alphatorquevirus/review.html"]
    assert b"Full tree unavailable" in result["candidates/alphatorquevirus-whole.html"]


@pytest.mark.parametrize("error", ["digest", "other_hold", "closed", "second_orf", "mixed", "missing", "other_case"])
def test_conflicting_review_does_not_disable_other_tips(error):
    bundle, _, key = sample()
    files = bundle["files"]
    review = json.loads(files["review.json"])
    row = review["records"][key]
    if error == "digest":
        row["recombination"]["sequence_sha256"] = "0" * 64
    if error == "other_hold":
        row["reasons"].append("invalid")
    if error == "closed":
        row["status"] = "validated"
    if error == "second_orf":
        state.observe_review(review, files, accession=ACC, sequence="ATGAAATAA", reasons=["multiple_species"],
                             kind="orf1", origin="test")
    if error == "mixed":
        next(x for x in review["records"].values() if x["accession"] == ACC and x["kinds"] == ["download"])["reasons"] = ["no_hit"]
    if error == "missing":
        files.pop(row["sequence_file"])
    if error == "other_case":
        row["recombination"]["species"] = []
    files["review.json"] = state.json_bytes(review)
    bundle["state"]["review_sha256"] = state.sha(files["review.json"])
    no_hits, multi = review_sets(GENUS, bundle, [])
    assert set(no_hits) == {NO_HIT} and multi == {}
    assert no_hits == review_sequences(GENUS, bundle, [])
