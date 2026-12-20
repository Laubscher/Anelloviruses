"""Mixed requests derive the Ignored view during trusted Git persistence."""

import hashlib
import json
import shutil

import pytest

from scanellome_db import candidate_actions as actions
import test_persist_retry
from test_candidate_annotation_actions import remote_parent, virtual_commit
from test_review_batch_intake import ID, REQUEST, commit
from test_review_removal import GENUS, decision, quality_repo, submit


LIST = f".github/requests/review-ignored/{GENUS}/2026.1.json"
SCOPE = dict(schema="scanellome-ignored-reviews-v1", genus=GENUS, target_version="2026.1")


@pytest.fixture
def mixed(quality_repo, tmp_path, monkeypatch):
    repo, bundle = quality_repo
    data = dict(schema="scanellome-candidate-curation-request-v1", request_id=ID, genus=GENUS,
                action="review_batch", expected_state_sha256=bundle["state_sha256"],
                decisions=[dict(action="exclude", species="", review_id=decision(bundle, "XY123451")["review_id"])],
                ignore_accessions=["XY123453"])
    monkeypatch.chdir(repo.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data))
    origin = commit()
    event = tmp_path / "push.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    output = tmp_path / "artifact"
    result = submit(repo, output, dict(data, actor="tester", origin=origin, run_id="123"))
    info = actions.prepare_producer(repo.root, output, result, base_sha=origin, origin_sha=origin,
                                    run_id=123, run_attempt=1)
    assert LIST not in [r["path"] for r in info["changes"]]
    pristine = tmp_path / "pristine"
    actions.git(".", "clone", "-q", str(repo.root), str(pristine))
    env = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_EVENT_NAME="push",
               GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event), GITHUB_REF="refs/heads/dev",
               GITHUB_SHA=origin, GITHUB_RUN_ID="123")
    return pristine, output, env


def ignored(repo, revision):
    return json.loads(actions.git(repo, "show", revision + ":" + LIST))


def test_mixed_ignores_single_atomic_commit(mixed):
    repo, output, env = mixed
    with pytest.raises(ValueError):
        actions.finalize_candidates(repo, output, restore=True, run_context=env | {"GITHUB_ACTOR": "other"})
    result = actions.finalize_candidates(repo, output, restore=True, run_context=env)
    source = result["source_sha"]
    assert ignored(repo, source) == dict(SCOPE, ignored=["XY123453"])
    assert not (repo / LIST).exists()
    assert actions.git(repo, "rev-parse", source + "^").decode().strip() == env["GITHUB_SHA"]
    assert result["changes"][-1] == dict(path=LIST, sha256=hashlib.sha256(
        actions.git(repo, "show", source + ":" + LIST)).hexdigest())
    ledger = json.loads(actions.git(repo, "show", source + f":candidates/{GENUS}/review.json"))
    assert {row["status"] for row in ledger["records"].values() if row["accession"] == "XY123453"} == {"open"}
    assert {row["status"] for row in ledger["records"].values() if row["accession"] == "XY123451"} == {"rejected"}


def test_mixed_ignores_cannot_be_supplied_in_prepared_manifest(mixed):
    repo, output, env = mixed
    path = output / actions.PRODUCER
    info = json.loads(path.read_bytes())
    info["changes"].append({"path": LIST, "sha256": "a" * 64})
    path.write_text(json.dumps(info))
    with pytest.raises(ValueError, match="Unauthorized"):
        actions.finalize_candidates(repo, output, restore=True, run_context=env)
    assert not (repo / LIST).exists()


def test_mixed_ignores_merge_latest_parent_and_recover_retry(mixed, monkeypatch, tmp_path):
    repo, output, env = mixed
    retry = tmp_path / "retry"
    shutil.copytree(output, retry)

    def change(parent, acc):
        return virtual_commit(repo, parent, path=LIST, raw=json.dumps(dict(SCOPE, ignored=[acc])).encode())

    first = change(env["GITHUB_SHA"], "OLD")
    latest = change(first, "NEW")
    original = remote_parent(repo, first, monkeypatch)
    attempts = []

    def push(root, source, **kwargs):
        attempts.append(source)
        original(root, "update-ref", "refs/remotes/origin/dev", latest if len(attempts) == 1 else source)
        return len(attempts) == 2

    monkeypatch.setattr(actions, "push_candidate", push)
    result = actions.finalize_candidates(repo, output, restore=True, run_context=env, push=True, token="test")
    assert len(attempts) == 2 and result["commit_parent_sha"] == latest
    assert ignored(repo, attempts[0])["ignored"] == ["OLD", "XY123453"]
    assert ignored(repo, attempts[1])["ignored"] == ["NEW", "XY123453"]
    later = change(attempts[1], "LATEST")
    original(repo, "update-ref", "refs/remotes/origin/dev", later)
    original(repo, "restore", "--source=HEAD", "--worktree", ".")
    info = actions.finalize_candidates(repo, retry, restore=True, run_context=env | {"GITHUB_RUN_ATTEMPT": "2"},
                                       push=True, token="test")
    assert info["source_sha"] == attempts[1] and len(attempts) == 2
    assert ignored(repo, "origin/dev")["ignored"] == ["LATEST"]
    monkeypatch.setattr(test_persist_retry, "REQUEST", LIST)
    test_persist_retry.verify(repo, retry, info, before=latest, after=later)


def test_concurrent_ignore_is_idempotent(mixed, monkeypatch):
    repo, output, env = mixed
    raw = json.dumps(dict(SCOPE, ignored=["XY123453", "AA1"])).encode()
    latest = virtual_commit(repo, env["GITHUB_SHA"], path=LIST, raw=raw)
    remote_parent(repo, latest, monkeypatch)
    monkeypatch.setattr(actions, "push_candidate", lambda *a, **k: True)
    info = actions.finalize_candidates(repo, output, restore=True, run_context=env, push=True, token="test")
    assert actions.git(repo, "show", info["source_sha"] + ":" + LIST) == raw
    assert not any(row["path"] == LIST for row in info["changes"])


@pytest.mark.parametrize("bad", [{"target_version": "2027.1"}, {"ignored": ["XY", "XY"]}, {"ignored": ["bad/path"]}])
def test_mixed_ignores_refuse_corrupt_shared_list(mixed, bad, monkeypatch):
    repo, output, env = mixed
    raw = json.dumps(dict(SCOPE, ignored=[]) | bad).encode()
    remote_parent(repo, virtual_commit(repo, env["GITHUB_SHA"], path=LIST, raw=raw), monkeypatch)
    monkeypatch.setattr(actions, "push_candidate", lambda *a, **k: pytest.fail("Unexpected push"))
    with pytest.raises(ValueError, match="[Ii]gnored reviews"):
        actions.finalize_candidates(repo, output, restore=True, run_context=env, push=True, token="test")
