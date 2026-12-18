"""A job retry may reuse a previously verified delta from the same run."""

import json
import shutil
import subprocess

import pytest

from scanellome_db import candidate_actions as actions, candidate_artifacts as artifacts
from test_candidate_actions import checkout, prepare
from test_candidate_annotation_actions import virtual_commit, remote_parent


def context(base, attempt):
    return dict(GITHUB_REPOSITORY=artifacts.REPOSITORY, GITHUB_REF="refs/heads/dev",
                GITHUB_SHA=base, GITHUB_RUN_ID="123", GITHUB_RUN_ATTEMPT=str(attempt))


def verify(repo, output, info, before=None, after=None):
    class CommitAPI:
        def get(self, path):
            if path.startswith("/compare/"):
                origin, target = path.split("/")[-1].split("...")
                target = "origin/dev" if target == "dev" else target
                assert actions.git(repo, "merge-base", origin, target).decode().strip() == origin
                result = dict(status="ahead", merge_base_commit={"sha": origin})
                if before and target == before:
                    result["files"] = [{"filename": REQUEST, "status": "added"}]
                return result
            if before and path == f"/git/trees/{before}?recursive=1":
                return dict(truncated=False, tree=[dict(path=REQUEST, type="blob", mode="100644")])
            sha = info["source_sha"]
            assert path == "/commits/" + sha
            return {"parents": [{"sha": actions.git(repo, "rev-parse", sha+"^").decode().strip()}],
                    "commit": {"message": actions.git(repo, "log", "-1", "--format=%B", sha).decode()}}

    run = dict(id=123, run_attempt=info["run_attempt"], head_sha=info["origin_sha"])
    assert artifacts.committed_source(output, run, CommitAPI()) == (info["source_sha"], info)
    if after:
        assert actions.git(repo, "rev-parse", "origin/dev").decode().strip() == after


REQUEST = ".github/requests/curation/Hetorquevirus/bff48fb6-bff5-40fc-b737-ed88634113a4.json"


def test_retry_then_recover_after_a_successful_push(checkout, tmp_path, monkeypatch):
    prepared = tmp_path / "prepared"
    base = prepare(checkout, prepared)["base_sha"]
    source = tmp_path / "source"
    subprocess.run(["git", "clone", "-q", str(checkout), str(source)], check=True)
    pending = virtual_commit(source, base, path=REQUEST)
    original = remote_parent(source, pending, monkeypatch)
    pushed = []

    def push(repo, commit, **kwargs):
        pushed.append(commit)
        original(repo, "update-ref", "refs/remotes/origin/dev", commit)
        return True

    monkeypatch.setattr(actions, "push_candidate", push)
    artifact = tmp_path / "artifact"
    shutil.copytree(prepared, artifact)
    for key, value in context(base, 2).items():
        monkeypatch.setenv(key, value)
    monkeypatch.setenv("GITHUB_ACTIONS", "true")
    monkeypatch.setenv("GH_TOKEN", "test")
    assert actions.main(["finalize", "--repo", str(source), "--input", str(artifact), "--restore", "--push"]) == 0
    info = json.loads((artifact / actions.PRODUCER).read_bytes())
    assert info["prepared_attempt"] == 1 and info["run_attempt"] == 2
    assert info["commit_parent_sha"] == pending
    assert pushed == [info["source_sha"]]
    verify(source, artifact, info, before=pending)
    later = virtual_commit(source, info["source_sha"])
    original(source, "update-ref", "refs/remotes/origin/dev", later)
    original(source, "restore", "--source=HEAD", "--worktree", "src/accessions.tsv")
    for row in info["changes"]:
        if row["path"] != "src/accessions.tsv":
            (source / row["path"]).unlink()
    recovered = actions.finalize_candidates(source, prepared, restore=True, push=True, token="test",
                                            run_context=context(base, 3))
    assert recovered["run_attempt"] == 3 and recovered["commit_attempt"] == 2
    assert recovered["prepared_attempt"] == 1 and recovered["commit_parent_sha"] == pending
    assert pushed == [recovered["source_sha"]]
    verify(source, prepared, recovered, before=pending, after=later)


@pytest.mark.parametrize("wrong", [
    {"GITHUB_RUN_ID": "124"}, {"GITHUB_RUN_ATTEMPT": "0"}, {"GITHUB_SHA": "a"*40},
    {"GITHUB_REF": "refs/heads/main"}, {"GITHUB_REPOSITORY": "elsewhere/Anelloviruses"},
])
def test_foreign_artifact_cannot_be_relabelled(wrong):
    info = dict(run_id=123, run_attempt=1, origin_sha="b"*40)
    with pytest.raises(ValueError, match="Prepared artifact"):
        actions.bind_to_run(info, {**context(info["origin_sha"], 2), **wrong})


@pytest.mark.parametrize("change", ["tree", "advance", "message"])
def test_retry_requires_original_tree_and_provenance(checkout, tmp_path, monkeypatch, change):
    prepared = tmp_path / "prepared"
    base = prepare(checkout, prepared)["base_sha"]
    previous = tmp_path / "old"
    shutil.copytree(prepared, previous)
    first = actions.finalize_candidates(checkout, previous)
    commit = first["source_sha"]
    if change == "advance":
        commit = virtual_commit(checkout, commit, path="src/accessions.tsv")
    else:
        tree = actions.git(checkout, "rev-parse", (base if change == "tree" else commit) + "^{tree}").decode().strip()
        message = actions.producer_message(first, 4 if change == "message" else 1)
        commit = actions.git(checkout, "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                             "commit-tree", tree, "-p", base, data=message.encode()).decode().strip()
    remote_parent(checkout, commit, monkeypatch)
    monkeypatch.setattr(actions, "push_candidate", lambda *a, **kw: pytest.fail("Unexpected push"))
    with pytest.raises(ValueError, match="prepared data|annotation requests|does not match"):
        actions.finalize_candidates(checkout, prepared, push=True, token="test", run_context=context(base, 2))


def test_rejected_stale_commit_attempt_in_new_tree_artifact(tmp_path):
    producer = dict(schema=actions.SCHEMA, status="committed", persisted=True,
                    run_id=123, origin_sha="a"*40, run_attempt=3, prepared_attempt=2, commit_attempt=1)
    (tmp_path / actions.PRODUCER).write_text(json.dumps(producer))
    run = dict(id=123, head_sha="a"*40, run_attempt=3)
    with pytest.raises(ValueError, match="Inconsistent"):
        artifacts.committed_source(tmp_path, run, None)


def test_missing_prepared_manifest_cannot_pass_as_a_successful_push(tmp_path):
    with pytest.raises(ValueError, match="Missing candidate producer manifest"):
        actions.main(["finalize", "--input", str(tmp_path), "--restore", "--push"])
