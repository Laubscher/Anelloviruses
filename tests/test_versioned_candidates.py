"""Versioned downloads are derived, independently of the candidate artifact."""

import json

import pytest

from scanellome_db import candidate_actions as actions, candidate_annotations
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_fasta import export_name
from scanellome_db.candidate_state import load_candidate, sha
from test_candidate_actions import checkout
from test_candidate_annotations import prepared, request

GENUS = "Hetorquevirus"
ROOT = "candidates/Hetorquevirus_2026.1.fasta"


def test_local_annotations_and_noop_repair(prepared, tmp_path):
    repo, representative, _ = prepared
    first = load_candidate(repo, GENUS)
    path = repo.root / export_name(GENUS, first["state"])
    assert path.read_bytes() == first["files"]["representatives.fasta"]
    path.unlink()
    cycle = candidate_cycle(repo, [GENUS], tmp_path / "resync", refresh_only=True)
    assert cycle["status"] == "ready" and not cycle["changed_files"]
    assert path.read_bytes() == first["files"]["representatives.fasta"]
    request(repo, representative)
    assert candidate_annotations.apply_requests(repo, tmp_path / "annotations")["status"] == "ready"
    updated = load_candidate(repo, GENUS)
    assert path.read_bytes() == updated["files"]["representatives.fasta"]
    assert path.read_bytes() != first["files"]["representatives.fasta"]


def test_refuse_unrelated_download_before_replacing_snapshot(prepared, tmp_path):
    repo, _, _ = prepared
    first = load_candidate(repo, GENUS)
    target = repo.root / f"candidates/{GENUS}_2028.1.fasta"
    target.write_bytes(b"local file")
    result = candidate_cycle(repo, [GENUS], tmp_path / "other", refresh_only=True, version="2028.1")
    assert result["status"] == "incomplete"
    assert "unrelated FASTA" in result["exports"][0]["error"]
    assert load_candidate(repo, GENUS) == first
    assert target.read_bytes() == b"local file"


def _produce(repo, output, version, data):
    base = actions.git(repo, "rev-parse", "HEAD").decode().strip()
    state = dict(genus=GENUS, target_version=version, representatives_sha256=sha(data))
    folder = repo / "candidates" / GENUS
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "state.json").write_text(json.dumps(state))
    (folder / "representatives.fasta").write_bytes(data)
    names = [f"candidates/{GENUS}/{name}" for name in ("state.json", "representatives.fasta")]
    actions.prepare_producer(repo, output, {"status": "ready", "changed_files": names},
                             base_sha=base, origin_sha=base, run_id=123, run_attempt=1)
    return actions.finalize_candidates(repo, output)


def test_commit_uses_verified_blob_and_retires_only_the_previous_export(checkout, tmp_path):
    first = _produce(checkout, tmp_path / "first", "2026.1", b">TEST\nACG\n")
    assert actions.git(checkout, "show", first["source_sha"] + ":" + ROOT) == b">TEST\nACG\n"
    assert not actions.allowed_path(ROOT)
    actions.git(checkout, "update-ref", "HEAD", first["source_sha"])
    (checkout / ROOT).write_bytes(b"unrelated local change")
    second = _produce(checkout, tmp_path / "second", "2026.2.rc1", b">TEST\nAAA\n")
    commit = second["source_sha"]
    assert not actions.git(checkout, "ls-tree", commit, "--", ROOT)
    assert actions.git(checkout, "show", commit + ":candidates/Hetorquevirus_2026.2.rc1.fasta") == b">TEST\nAAA\n"
    assert (checkout / ROOT).read_bytes() == b"unrelated local change"
    assert {r["path"]: r["sha256"] for r in second["changes"]}[ROOT] is None


@pytest.mark.parametrize("label", ["../2026.1", "2026.1/other", "2026.1.fasta"])
def test_reject_untrusted_candidate_names(checkout, tmp_path, label):
    with pytest.raises(ValueError, match="YYYY"):
        _produce(checkout, tmp_path / "bad", label, b">TEST\nACG\n")
