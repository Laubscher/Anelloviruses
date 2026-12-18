"""Only unambiguous ORF1s from the same open review are tree inputs."""

from copy import deepcopy

import pytest

from scanellome_db.candidate_state import empty_review, json_bytes, observe_review, sha
from scanellome_db.config import GROUPS
from scanellome_db.no_hit import review_sequences


GENUS = "Gammatorquevirus"
ACC = "XY100001"
ORF = "ATGAAATAA"


def add(review, files, acc=ACC, seq=ORF, *, kind="orf1", reasons=("no_hit",)):
    key = observe_review(review, files, accession=acc, sequence=seq, kind=kind,
                         reasons=reasons, origin="test")
    return review["records"][key]


def bundle(review, files, members=None, tree=None):
    files = files.copy()
    state = {"genus": review["genus"]}
    for name, data in (("review", review), ("members", members or {}), ("tree_snapshot", tree or {})):
        files[name + ".json"] = json_bytes(data)
        state[name + "_sha256"] = sha(files[name + ".json"])
    return {"state": state, "files": files}


@pytest.mark.parametrize("genus", sorted(GROUPS))
def test_only_review_orf1s_are_added_once_in_order_without_mutation(genus):
    review, files = empty_review(genus), {}
    add(review, files, "XY100003", "ATGCCCTAA", kind="download")
    add(review, files, "XY100003", "ATGCCCTAA")  # Same digest, both kinds.
    add(review, files, "XY100002", "ATGCAATAA", kind="download")
    add(review, files, seq="GCTA" + ORF, kind="download")
    row = add(review, files)
    data = bundle(review, files, members={ACC: {"status": "review", "sequence_sha256": row["sequence_sha256"]}})
    original = deepcopy(data)
    assert list(review_sequences(genus, data, []).items()) == [(ACC, ORF), ("XY100003", "ATGCCCTAA")]
    assert review_sequences(genus, data, iter([ACC + ".1", "XY100003"])) == {}
    assert data == original


@pytest.mark.parametrize("status", ["rejected", "validated", "superseded", "unknown"])
def test_no_closed_rows(status):
    review, files = empty_review(GENUS), {}
    add(review, files)["status"] = status
    assert review_sequences(GENUS, bundle(review, files), []) == {}


@pytest.mark.parametrize("conflict", [
    "two_orfs", "other_reason", "download_rejected", "mixed_reasons", "withdrawn",
    "pending_start", "member_excluded", "member_changed", "omitted", "excluded_at_hold",
])
def test_conflict_affects_only_its_accession(conflict):
    review, files = empty_review(GENUS), {}
    row = add(review, files)
    add(review, files, "XY100002", "ATGGGGTAA")
    members, tree = {}, {}
    if conflict == "two_orfs":
        add(review, files, seq="ATGCCCTAA")
    elif conflict == "other_reason":
        add(review, files, seq="ATGCCCTAA", kind="download", reasons=["invalid_orf"])
    elif conflict == "download_rejected":
        add(review, files, seq="ATGCCCTAA", kind="download")["status"] = "rejected"
    elif conflict == "mixed_reasons":
        row["reasons"].append("terminal_qc")
    elif conflict == "withdrawn":
        review["withdrawn"] = {ACC: {}}
    elif conflict == "pending_start":
        review["start_revisions"] = {ACC: [{"status": "pending"}]}
    elif conflict == "member_excluded":
        members[ACC] = {"status": "excluded"}
    elif conflict == "member_changed":
        members[ACC] = {"status": "review", "sequence_sha256": "f" * 64}
    elif conflict == "omitted":
        tree["omitted_records"] = [{"accession": ACC}]
    elif conflict == "excluded_at_hold":
        row["registry_status_at_hold"] = "excluded"
    assert review_sequences(GENUS, bundle(review, files, members, tree), []) == {"XY100002": "ATGGGGTAA"}


@pytest.mark.parametrize("error", [
    "missing", "file_hash", "sequence_hash", "path", "review_key", "extra_record",
    "wrong_header", "different_frame", "empty_coding", "bad_accession", "node_name",
])
def test_bad_orf_never_falls_back_to_a_download(error):
    review, files = empty_review(GENUS), {}
    seq = {"different_frame": "ATGAAAAC", "empty_coding": "TAA"}.get(error, ORF)
    acc = {"bad_accession": "X:1", "node_name": "NODE_1"}.get(error, ACC)
    row = add(review, files, acc, seq)
    name = row["sequence_file"]
    if error == "missing":
        del files[name]
    elif error == "file_hash":
        files[name] += b"\n"
    elif error == "sequence_hash":
        files[name] = files[name].replace(b"AAA", b"GGG")
        row["file_sha256"] = sha(files[name])
    elif error == "path":
        row["sequence_file"] = "../" + name
    elif error == "review_key":
        review["records"] = {"f" * 64: row}
    elif error == "extra_record":
        files[name] += b">extra\nATGCCCTAA\n"
        row["file_sha256"] = sha(files[name])
    elif error == "wrong_header":
        files[name] = f">wrong\n{seq}\n".encode()
        row["file_sha256"] = sha(files[name])
    add(review, files, acc, "ATGCCCTAA", kind="download")
    assert review_sequences(GENUS, bundle(review, files), []) == {}


def test_absent_or_inconsistent_snapshot():
    review, files = empty_review(GENUS), {}
    add(review, files)
    data = bundle(review, files)
    assert review_sequences(GENUS, None, []) == {}
    assert review_sequences(GENUS, {"files": {}}, []) == {}
    assert review_sequences("Alphatorquevirus", data, []) == {}
    assert review_sequences("Hetorquevirus", data, []) == {}
    data["files"]["review.json"] += b"\n"
    assert review_sequences(GENUS, data, []) == {}
