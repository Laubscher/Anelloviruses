"""An explicitly monitored incomplete triplet can be inspected only in HTML."""

from copy import deepcopy
import json

import pytest

from scanellome_db import candidate_pages
from scanellome_db.candidate_state import review_key
from test_candidate_pages import GENUS, encoded, make_plan, pages, sha256, snapshot_bundle


@pytest.fixture
def frame_bundle(monkeypatch):
    bundle = snapshot_bundle()
    files, state = bundle["files"], bundle["state"]
    seq = "ATG" * 739 + "AA"
    digest = sha256(seq.encode())
    monkeypatch.setattr(candidate_pages, "AB049607_SHA256", digest)
    key = review_key("AB049607", seq)
    path = f"sequences/{digest}.fasta"
    files[path] = (f">AB049607,GENUS={GENUS},GROUP=3b,SPECIES={GENUS}_homin23,"
                   f"GENOTYPE=E17,HOST=Pan_troglodytes,ICTV=False\n{seq}\n").encode()
    files["representatives.fasta"] += files[path]
    state["counts"]["representatives"] += 1
    descriptor = json.loads(files["tree_snapshot.json"])
    descriptor["representatives"].insert(0, "AB049607")
    descriptor["omitted_records"] = [{"accession": "AB049607", "reason": "orf1_frame"}]
    files["tree_snapshot.json"] = encoded(descriptor)
    members = json.loads(files["members.json"])
    members["AB049607"] = dict(status="eligible", representative="AB049607", sequence_sha256=digest)
    files["members.json"] = encoded(members)
    files["review.json"] = encoded({
        "records": {key: dict(accession="AB049607", sequence_file=path, file_sha256=sha256(files[path]),
                              status="validated", reasons=["candidate_tree:orf1_frame"], sequence_sha256=digest,
                              resolution=dict(action="accept_review", monitor=True, genus=GENUS, review_id=key))},
        "monitored": {"AB049607": dict(review_id=key, sequence_sha256=digest, attention=False, species=GENUS + "-homin23")},
    })
    for name, field in candidate_pages.state_files(state).items():
        state[field] = sha256(files[name])
    files["state.json"] = encoded(state)
    bundle["state_sha256"] = sha256(files["state.json"])
    return bundle


def test_frame_view_is_html_only(pages, frame_bundle):
    original = deepcopy(frame_bundle)
    result = make_plan(pages, frame_bundle)
    assert frame_bundle == original
    assert b'href="alphatorquevirus.html#ab049607-frame"' in result["candidates/index.html"]
    view = result["candidates/alphatorquevirus.html"]
    assert b'id="ab049607-frame"' in view
    assert b"<code>" + b"ATG " * 739 + b"AA<mark>-</mark></code>" in view
    for name, data in original["files"].items():
        assert result["candidates/alphatorquevirus/" + name] == data


@pytest.mark.parametrize("reason", ["digest", "absent", "pending", "disabled", "monitor", "omission", "in_tree"])
def test_frame_view_needs_exact_reviewed_omission(frame_bundle, monkeypatch, reason):
    files = frame_bundle["files"]
    reps = candidate_pages.validate_state(GENUS, frame_bundle)
    records, descriptor = candidate_pages.tree_inputs(GENUS, frame_bundle)
    review = json.loads(files["review.json"])
    row = next(iter(review["records"].values()))
    if reason == "digest":
        monkeypatch.setattr(candidate_pages, "AB049607_SHA256", "0" * 64)
    elif reason == "absent":
        del row["resolution"]
    elif reason == "pending":
        row["status"] = "pending"
    elif reason == "disabled":
        row["resolution"]["monitor"] = False
    elif reason == "monitor":
        review["monitored"]["AB049607"]["sequence_sha256"] = "0" * 64
    elif reason == "omission":
        descriptor["omitted_records"][0]["reason"] = "ignored"
    else:
        records.update(reps)
    files["review.json"] = encoded(review)
    assert not candidate_pages._frame_diagnostic(GENUS, frame_bundle, reps, records, descriptor)
