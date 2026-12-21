import hashlib
import importlib.util
import json
import os
from pathlib import Path

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_artifacts import REPOSITORY, WORKFLOW


GENUS = "Alphatorquevirus"
ID = "a1f43143-01cb-4b27-ab23-c5aa10faa912"
REQUEST = Path(".github/requests/curation") / GENUS / (ID + ".json")
LEGACY = Path(".github/requests/beta-gamma.txt")
STATE = Path("candidates") / GENUS / "state.json"


@pytest.fixture
def runner():
    path = Path(__file__).parents[1] / ".github/scripts/run_database.py"
    spec = importlib.util.spec_from_file_location("run_database", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def commit():
    actions.git(".", "add", ".")
    actions.git(".", "-c", "user.name=Tests", "-c", "user.email=test@example.invalid",
                "commit", "-qm", "change")
    return actions.git(".", "rev-parse", "HEAD").decode().strip()


class Runs:
    def __init__(self, head):
        self.run = dict(id=20, run_attempt=1, event="push", head_branch="dev", head_sha=head,
                        repository={"full_name": REPOSITORY}, head_repository={"full_name": REPOSITORY},
                        path=WORKFLOW, created_at="2026-01-04T12:00:00Z")

    def get(self, path):
        if path == "/actions/runs/20":
            return self.run
        assert path == "/actions/workflows/database.yml/runs?branch=dev&per_page=100&page=1"
        return {"workflow_runs": [self.run, dict(
            id=10, event="push", status="completed", created_at="2026-01-04T11:59:00Z",
            updated_at="2026-01-04T12:01:00Z",
        )]}


@pytest.fixture
def submit(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    root.mkdir()
    monkeypatch.chdir(root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    STATE.parent.mkdir(parents=True)
    STATE.write_text('{"generation": 4}')
    REQUEST.parent.mkdir(parents=True)
    before = commit()
    monkeypatch.setenv("REQUEST_MODE", "")
    monkeypatch.setenv("GITHUB_EVENT_PATH", str(tmp_path / "event.json"))

    def push(data, *, legacy=False, path=REQUEST):
        if data is not None:
            path.write_text(json.dumps(data))
        if legacy:
            LEGACY.write_text("check alpha")
        head = commit()
        monkeypatch.setenv("GITHUB_SHA", head)
        Path(os.environ["GITHUB_EVENT_PATH"]).write_text(json.dumps({
            "before": before, "after": head, "commits": [{"id": head}],
        }))
        return Runs(head)

    return push


def request():
    return dict(schema="scanellome-candidate-curation-request-v1", genus=GENUS, action="exclude",
                request_id=ID, species="", expected_state_sha256=hashlib.sha256(STATE.read_bytes()).hexdigest(),
                review_ids=["a" * 64, "b" * 64])


@pytest.mark.parametrize("size", [1, 2, 100])
def test_curation_without_github_added_field_runs_once_on_matching_state(submit, runner, size):
    data = request()
    if size == 1:
        data["review_id"] = data.pop("review_ids")[0]
    else:
        data["review_ids"] = [f"{i:064x}" for i in range(size)]
    api = submit(data)
    Path("newer.txt").write_text("dev advanced")
    commit()
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == ("exclude", GENUS, data)


def test_queue_rejects_stale_batch_with_actionable_summary(submit, tmp_path, monkeypatch):
    api = submit(request())
    STATE.write_text('{"generation": 5}')
    commit()
    monkeypatch.setattr(actions, "GitHub", lambda token: api)
    summary = tmp_path / "summary.md"
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(summary))
    with pytest.raises(ValueError, match="Candidate changed"):
        actions.main(["guard", "--run-id", "20", "--run-attempt", "1", "--out", str(tmp_path / "guard.json")])
    assert "Reload Review" in summary.read_text()
    assert not (tmp_path / "guard.json").exists()


@pytest.mark.parametrize("invalid", [
    {"action": "release"}, {"action": "withdraw"}, {"species": "other"},
    {"review_id": "a" * 64}, {"accessions": ["AC123"]}, {"review_ids": []},
    {"review_ids": ["a" * 64]}, {"review_ids": ["a" * 64, "a" * 64]},
    {"review_ids": [f"{i:064x}" for i in range(101)]}, {"review_ids": ["A" * 64, "b" * 64]},
    {"review_ids": [1, 2]}, {"review_ids": None}, {"review_ids": "b" * 64},
    {"unknown": 1},
])
def test_batch_intake_refuses_invalid_contract(submit, runner, invalid):
    submit(request() | invalid)
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


def test_legacy_trigger_runs_after_queue_wait(submit, runner):
    api = submit(None, legacy=True)
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == ("check", "alpha", None)


def test_guard_rejects_mixed_triggers(submit):
    api = submit(request(), legacy=True)
    with pytest.raises(ValueError, match="one candidate"):
        actions.processing_guard(api, 20, 1)


def test_guard_checks_identity_path_and_snapshot(submit):
    api = submit(request())
    api.run["head_sha"] = "0" * 40
    with pytest.raises(ValueError, match="revision changed"):
        actions.processing_guard(api, 20, 1)
    api.run["head_sha"] = os.environ["GITHUB_SHA"]
    REQUEST.write_text("changed")
    with pytest.raises(ValueError, match="changed after submission"):
        actions.processing_guard(api, 20, 1)


def test_guard_refuses_bad_request_name(submit):
    api = submit(request(), path=REQUEST.with_name("bad.json"))
    with pytest.raises(ValueError, match="one candidate"):
        actions.processing_guard(api, 20, 1)


def test_batch_intake_passes_all_ids_to_one_candidate_cycle(submit, runner, monkeypatch, tmp_path):
    data = request()
    submit(data)
    calls = []

    def cycle(repo, selected, destination, **options):
        calls.append((selected, options["resolution"]))
        return {"status": "ready", "changed_files": [], "exports": []}

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", cycle)
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setenv("GITHUB_ACTOR", "curator")
    monkeypatch.setenv("GITHUB_RUN_ID", "20")
    monkeypatch.setenv("GITHUB_OUTPUT", str(tmp_path / "outputs"))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary.md"))
    monkeypatch.setenv("UPDATE_STAGE", "prepare")
    runner.run()
    assert calls == [([GENUS], dict(data, actor="curator", origin=os.environ["GITHUB_SHA"], run_id="20"))]
    assert "persist_ready=true" in (tmp_path / "outputs").read_text()


def test_busy_runner_fails_instead_of_reporting_success(submit, runner, monkeypatch, tmp_path):
    summary = tmp_path / "summary"
    monkeypatch.setenv("REQUEST_MODE", "representatives")
    monkeypatch.setenv("REQUEST_GENERA", "beta gamma")
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(summary))
    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle",
                        lambda *args, **kwargs: {"status": "skipped", "reason": "busy"})
    with pytest.raises(RuntimeError, match="active local process"):
        runner.run()
    assert "No candidate was committed" in summary.read_text()


def test_start_revision_batch_matches_one_snapshot(submit, runner):
    data = request()
    del data["review_ids"], data["species"]
    data.update(action="revise_start", revisions=[
        dict(accession=f"XY{i:06d}", sequence_sha256=f"{i:064x}", start_nt=4 + i * 3) for i in range(100)
    ])
    api = submit(data)
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == ("revise_start", GENUS, data)


def test_start_revision_batch_disallows_mixed_or_duplicate_edits():
    from scanellome_db.start_revision import requested_starts

    row = dict(accession="XY100001", start_nt=4, sequence_sha256="a" * 64)
    for rows in (None, [], [None], [row, row], [row] * 101, [dict(row, extra=1)],
                 [dict(row, start_nt=True)], [dict(row, sequence_sha256="bad")]):
        with pytest.raises(ValueError):
            requested_starts(dict(action="revise_start", revisions=rows))
    for key in ("accessions", "review_ids", "sequence_sha256", "start_nt"):
        with pytest.raises(ValueError):
            requested_starts(dict(action="revise_start", revisions=[row], **{key: None}))
