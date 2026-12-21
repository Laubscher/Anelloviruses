"""Queued metadata requests and request-only advances of the dev branch."""

import copy
import importlib.util
import json
from pathlib import Path
import tempfile

import pytest
import yaml

from scanellome_db import candidate_actions as actions, candidate_artifacts as artifacts
from test_candidate_actions import checkout, prepare
from test_candidate_artifacts import API, prepare as prepare_artifact


REQUEST = ".github/requests/candidate-annotations/Hetorquevirus.json"


def virtual_commit(repo, base, path=REQUEST, raw=b'{"request_id":"new"}\n', mode="100644", delete=None):
    with tempfile.TemporaryDirectory() as tmp:
        index = Path(tmp) / "index"
        actions.git(repo, "read-tree", base, index=index)
        blob = actions.git(repo, "hash-object", "-w", "--stdin", data=raw).decode().strip()
        actions.git(repo, "update-index", "--add", "--cacheinfo", mode + "," + blob + "," + path, index=index)
        if delete:
            actions.git(repo, "update-index", "--force-remove", delete, index=index)
        tree = actions.git(repo, "write-tree", index=index).decode().strip()
        return actions.git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                           "commit-tree", tree, "-p", base, data=b"Save genotype request\n").decode().strip()


def remote_parent(repo, parent, monkeypatch):
    original = actions.git
    original(repo, "update-ref", "refs/remotes/origin/dev", parent)

    def offline(root, *args, **kwargs):
        if args[:2] == ("remote", "get-url"):
            return ("https://github.com/" + artifacts.REPOSITORY + "\n").encode()
        if args and args[0] == "fetch":
            return b""
        return original(root, *args, **kwargs)
    monkeypatch.setattr(actions, "git", offline)
    return original


def test_new_request_is_preserved_when_processing_result_is_persisted(checkout, tmp_path, monkeypatch):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    parent = virtual_commit(checkout, info["base_sha"])
    remote_parent(checkout, parent, monkeypatch)
    pushed = []
    monkeypatch.setattr(actions, "push_candidate", lambda repo, source, **kwargs: pushed.append(source) or True)
    result = actions.finalize_candidates(checkout, output, push=True, token="test")
    assert result["base_sha"] == info["base_sha"] and result["commit_parent_sha"] == parent
    assert actions.git(checkout, "rev-parse", result["source_sha"] + "^").decode().strip() == parent
    assert actions.git(checkout, "show", result["source_sha"] + ":" + REQUEST) == b'{"request_id":"new"}\n'
    assert actions.git(checkout, "show", result["source_sha"] + ":candidates/Hetorquevirus/state.json") == b"{}\n"
    assert pushed == [result["source_sha"]] and result["persisted"]
    assert actions.git(checkout, "rev-parse", "HEAD").decode().strip() == info["base_sha"]


@pytest.mark.parametrize("path,mode,delete", [
    ("src/data.json", "100644", None), ("scanellome_db/module.py", "100644", None),
    ("FASTA/Hetorquevirus_2027.1.fasta", "100644", None),
    (".github/requests/candidate-annotations/Unknown.json", "100644", None),
    (REQUEST, "120000", None), (REQUEST, "100644", "unrelated.txt"),
])
def test_parent_advance_never_accepts_data_code_symlinks_or_hidden_deletions(checkout, tmp_path, monkeypatch, path, mode, delete):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    parent = virtual_commit(checkout, info["base_sha"], path=path, mode=mode, delete=delete)
    remote_parent(checkout, parent, monkeypatch)
    monkeypatch.setattr(actions, "push_candidate", lambda *a, **k: pytest.fail("Unverified state was pushed"))
    with pytest.raises(ValueError, match="beyond annotation requests|regular committed file"):
        actions.finalize_candidates(checkout, output, push=True, token="test")
    assert json.loads((output / actions.PRODUCER).read_bytes())["status"] == "prepared"


def test_push_race_retries_only_after_revalidating_a_new_request_parent(checkout, tmp_path, monkeypatch):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    original = remote_parent(checkout, info["base_sha"], monkeypatch)
    next_parent = virtual_commit(checkout, info["base_sha"])
    pushed = []

    def push(repo, source, **kwargs):
        pushed.append(source)
        if len(pushed) == 1:
            original(repo, "update-ref", "refs/remotes/origin/dev", next_parent)
            return False
        return True
    monkeypatch.setattr(actions, "push_candidate", push)
    result = actions.finalize_candidates(checkout, output, push=True, token="test")
    assert len(pushed) == 2 and pushed[0] != pushed[1]
    assert result["commit_parent_sha"] == next_parent
    assert original(checkout, "show", result["source_sha"] + ":" + REQUEST)


def test_unchanged_output_keeps_original_source_when_new_requests_arrive(checkout, tmp_path, monkeypatch):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    output = tmp_path / "artifact"
    output.mkdir()
    actions.prepare_producer(checkout, output, {"status": "skipped", "changed_files": []},
                             base_sha=base, origin_sha=base, run_id=123, run_attempt=1)
    remote_parent(checkout, virtual_commit(checkout, base), monkeypatch)
    monkeypatch.setattr(actions, "push_candidate", lambda *a, **k: pytest.fail("No new data to push"))
    result = actions.finalize_candidates(checkout, output, push=True, token="test")
    assert result["source_sha"] == result["commit_parent_sha"] == base
    assert result["status"] == "unchanged"


def test_request_race_retries_are_bounded_and_leave_the_payload_unapplied(checkout, tmp_path, monkeypatch):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    original = remote_parent(checkout, info["base_sha"], monkeypatch)
    parents, attempts = [info["base_sha"]], []

    def push(repo, source, **kwargs):
        attempts.append(source)
        parents.append(virtual_commit(repo, parents[-1], raw=json.dumps({"attempt": len(attempts)}).encode()))
        original(repo, "update-ref", "refs/remotes/origin/dev", parents[-1])
        return False
    monkeypatch.setattr(actions, "push_candidate", push)
    with pytest.raises(ValueError, match="kept advancing"):
        actions.finalize_candidates(checkout, output, push=True, token="test")
    assert len(attempts) == 3
    assert json.loads((output / actions.PRODUCER).read_bytes())["status"] == "prepared"
    assert original(checkout, "rev-parse", "HEAD").decode().strip() == info["base_sha"]


@pytest.mark.parametrize("output,code,expected", [
    (b"ok", 0, True),
    (b"!\t[rejected] (fetch first)", 1, False),
    (b"!\t[rejected] (non-fast-forward)", 1, False),
    (b"!\t[remote rejected] (protected branch)", 1, None),
    (b"", 128, None),
])
def test_push_retries_only_git_non_fast_forward_rejections(tmp_path, monkeypatch, output, code, expected):
    import subprocess

    monkeypatch.setattr(actions.subprocess, "run", lambda *a, **k:
                        subprocess.CompletedProcess(a, code, stdout=output, stderr=b"private diagnostics"))
    if expected is None:
        with pytest.raises(RuntimeError, match="write access") as raised:
            actions.push_candidate(tmp_path, "a" * 40, token="private token")
        assert "private" not in str(raised.value)
    else:
        assert actions.push_candidate(tmp_path, "a" * 40, token="private token") is expected


def producer_api(tmp_path):
    origin, base, parent, source = (letter * 40 for letter in "abcd")
    producer = dict(schema=actions.SCHEMA, status="committed", persisted=True, run_id=123,
                    run_attempt=1, origin_sha=origin, base_sha=base, source_sha=source, commit_parent_sha=parent)
    (tmp_path / actions.PRODUCER).write_text(json.dumps(producer))

    class ProvenanceAPI:
        changes = [dict(filename=REQUEST, status="added")]
        truncated = False
        mode = "100644"
        commit_parent = parent

        def get(self, path):
            if path.startswith("/compare/"):
                earlier = path.rsplit("/", 1)[1].split("...")[0]
                return dict(status="ahead", merge_base_commit={"sha": earlier}, files=copy.deepcopy(self.changes))
            if path == f"/git/trees/{parent}?recursive=1":
                return dict(truncated=self.truncated, tree=[dict(path=REQUEST, type="blob", mode=self.mode)])
            assert path == "/commits/" + source
            return dict(parents=[{"sha": self.commit_parent}], commit={"message": "\n".join([
                "Producer-Run: 123", "Producer-Attempt: 1", "Producer-Origin: " + origin])})
    return dict(id=123, run_attempt=1, head_sha=origin), producer, ProvenanceAPI()


def test_artifact_verifies_request_only_parent_and_actual_source_parent(tmp_path):
    run, producer, api = producer_api(tmp_path)
    assert artifacts.committed_source(tmp_path, run, api) == (producer["source_sha"], producer)


@pytest.mark.parametrize("change", ["code", "rename", "removed", "truncated_files", "truncated_tree", "symlink", "wrong_parent"])
def test_artifact_rejects_unverified_advanced_parent(tmp_path, change):
    run, producer, api = producer_api(tmp_path)
    if change == "code":
        api.changes = [dict(filename="scanellome_db/code.py", status="modified")]
    elif change == "rename":
        api.changes = [dict(filename=REQUEST, status="renamed", previous_filename="code.py")]
    elif change == "removed":
        api.changes = [dict(filename=REQUEST, status="removed")]
    elif change == "truncated_files":
        api.changes *= 300
    elif change == "truncated_tree":
        api.truncated = True
    elif change == "symlink":
        api.mode = "120000"
    else:
        api.commit_parent = "e" * 40
    with pytest.raises(ValueError):
        artifacts.committed_source(tmp_path, run, api)


def test_annotation_workflow_preserves_queue_and_permission_boundaries():
    root = Path(__file__).parents[1] / ".github/workflows"
    load = lambda name: yaml.load((root / name).read_text(), Loader=yaml.BaseLoader)
    annotation, trees, database = map(load, ("candidate-annotations.yml", "candidate-trees.yml", "database.yml"))
    assert annotation["name"] in trees["on"]["workflow_run"]["workflows"]
    assert annotation["on"]["push"] == {"branches": ["dev"], "paths": [".github/requests/candidate-annotations/*.json"]}
    assert annotation["concurrency"] == database["concurrency"]
    assert annotation["permissions"]["contents"] == "read"
    assert annotation["jobs"]["persist"]["permissions"]["contents"] == "write"
    assert annotation["jobs"]["persist"]["concurrency"] == database["jobs"]["persist"]["concurrency"]
    process = annotation["jobs"]["annotate"]["steps"]
    assert not any("guard" in step.get("run", "") for step in process)
    assert process[0]["with"]["ref"] == "dev" and process[0]["with"]["persist-credentials"] == "false"
    assert all("GH_TOKEN" not in step.get("env", {}) for step in process)
    assert not any("sudo" in step.get("run", "") for step in process)
    upload = annotation["jobs"]["persist"]["steps"][-1]
    assert upload["with"]["name"] == "scanellome-database-${{ github.run_id }}"
    for workflow in (annotation, trees, load("candidate-tree-jobs.yml"),
                     load("candidate-iq-unit.yml"), load("candidate-iq-stage.yml")):
        for job in workflow["jobs"].values():
            for step in job.get("steps", []):
                if step.get("uses", "").startswith("actions/upload-artifact@"):
                    assert step["uses"].endswith("cf430e030ddbb5b0abf93d22962f4752f3646cd9")
                    assert step["with"]["archive"] == "true"


def test_annotation_workflow_is_a_trusted_producer_with_correct_provenance(tmp_path):
    api = API()
    api.run["path"] = artifacts.ANNOTATION_WORKFLOW
    result = prepare_artifact(tmp_path, api)
    assert result["source_workflow"] == artifacts.ANNOTATION_WORKFLOW
    assert result["ready"]
    api.run["path"] = ".github/workflows/random-annotations.yml"
    with pytest.raises(ValueError, match="Unexpected producer workflow"):
        artifacts.validate_run(api.run, 123)


def test_annotation_ledger_is_the_only_new_allowed_persistence_path():
    assert actions.allowed_path("candidates/Hetorquevirus/annotations.json")
    assert not actions.allowed_path(REQUEST)
    assert not actions.allowed_path("candidates/Unclassified/annotations.json")
    assert not actions.allowed_path("candidates/Hetorquevirus/annotations.py")


def test_annotation_cli_uses_shared_request_processor(repo, tmp_path, monkeypatch):
    from scanellome_db.cli import execute, parser
    from scanellome_db import candidate_annotations

    captured = []
    monkeypatch.setattr(candidate_annotations, "apply_requests", lambda *args, **kwargs:
                        captured.append((args, kwargs)) or {"status": "ready", "exports": []})
    args = parser().parse_args(["candidate-annotate", "small", "--repo", str(repo.root), "--out", str(tmp_path / "out")])
    assert execute(args)["status"] == "ready"
    assert captured[0][1] == {"genera": ["small"]}


def script():
    path = Path(__file__).parents[1] / ".github/scripts/run_candidate_annotations.py"
    spec = importlib.util.spec_from_file_location("annotation_runner", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_annotation_runner_prepares_rejection_receipts_for_persistence(checkout, tmp_path, monkeypatch):
    module = script()
    runner = tmp_path / "runner"
    output = tmp_path / "outputs"
    summary = tmp_path / "step-summary"
    monkeypatch.chdir(checkout)
    for key, value in {"RUNNER_TEMP": str(runner), "GITHUB_OUTPUT": str(output),
                       "GITHUB_STEP_SUMMARY": str(summary), "GITHUB_RUN_ID": "123",
                       "GITHUB_RUN_ATTEMPT": "1", "REQUEST_GENERA": "he"}.items():
        monkeypatch.setenv(key, value)
    monkeypatch.delenv("GITHUB_SHA", raising=False)

    def apply(repo, target, *, genera):
        assert genera == ["Hetorquevirus"]
        target.mkdir(parents=True)
        path = checkout / "candidates/Hetorquevirus/annotations.json"
        path.parent.mkdir(parents=True)
        path.write_text('{"receipt":"rejected stale state"}\n')
        return {"status": "incomplete", "exports": [], "changed_files": [path.relative_to(repo).as_posix()]}
    monkeypatch.setattr(module, "apply_requests", apply)
    result = module.run()
    assert result["status"] == "incomplete"
    info = json.loads((runner / "scanellome" / actions.PRODUCER).read_bytes())
    assert info["cycle_status"] == "incomplete" and info["run_id"] == 123
    assert "persist_ready=true" in output.read_text()
    assert "rejection receipts" in summary.read_text()
    assert (runner / "scanellome/commit-files/candidates/Hetorquevirus/annotations.json").is_file()


def test_annotation_runner_does_not_silently_drop_a_busy_request(checkout, tmp_path, monkeypatch):
    module = script()
    monkeypatch.chdir(checkout)
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setenv("REQUEST_GENERA", "")
    monkeypatch.setattr(module, "apply_requests", lambda *a, **k: {"status": "skipped", "reason": "busy"})
    with pytest.raises(RuntimeError, match="retry the saved annotation"):
        module.run()
    assert not (tmp_path / "scanellome" / actions.PRODUCER).exists()


@pytest.mark.parametrize("outcome", ["failed", "rejected", "partial"])
def test_annotation_runner_distinguishes_rejection_from_processing_failure(checkout, tmp_path, monkeypatch, outcome):
    module = script()
    monkeypatch.chdir(checkout)
    summary, output = tmp_path / "summary", tmp_path / "outputs"
    for key, value in dict(RUNNER_TEMP=tmp_path, REQUEST_GENERA="", GITHUB_STEP_SUMMARY=summary,
                           GITHUB_OUTPUT=output).items():
        monkeypatch.setenv(key, str(value))
    monkeypatch.delenv("GITHUB_SHA", raising=False)
    result = dict(status="ready" if outcome == "rejected" else "incomplete",
                  exports=[], requests=[dict(status="skipped")], changed_files=[])
    if outcome == "partial":
        result["requests"].append(dict(status="applied"))
    result["requests"].append(dict(status="rejected" if outcome == "rejected" else "failed",
                                   reason="private diagnostic text"))
    if outcome != "failed":
        result["exports"].append(dict(genus="Hetorquevirus", status="ready"))
    monkeypatch.setattr(module, "apply_requests", lambda *a, **k: result)
    if outcome == "failed":
        with pytest.raises(RuntimeError, match="No annotation request"):
            module.run()
        assert not output.exists()
        assert not (tmp_path / "scanellome" / actions.PRODUCER).exists()
    else:
        module.run()
        assert "persist_ready=true" in output.read_text()
    report = summary.read_text()
    assert "private diagnostic text" not in report and "ready" not in report
    assert ("1 rejected" if outcome == "rejected" else "1 failed") in report
    assert ("1 applied" if outcome == "partial" else "0 applied") in report


def test_tree_cli_passes_optional_candidate_page_cache(repo, tmp_path, monkeypatch):
    from scanellome_db.cli import execute, parser
    from scanellome_db import candidate_trees

    captured = []
    monkeypatch.setattr(candidate_trees, "build_previews", lambda *args, **kwargs:
                        captured.append(kwargs) or {"status": "ready"})
    cache = tmp_path / "pages"
    args = parser().parse_args(["candidate-trees", "--input", str(tmp_path / "exports"),
                               "--out", str(tmp_path / "trees"), "--repo", str(repo.root),
                               "--reuse-pages", str(cache)])
    assert execute(args)["status"] == "ready"
    assert captured[0]["reuse_pages"] == cache
