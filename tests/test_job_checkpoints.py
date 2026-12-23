"""Exercise separate runners with only the archived files carried across jobs."""

import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest
import yaml

from scanellome_db import acquisition, candidate_actions as actions, candidate_cycle, pipeline
from scanellome_db import job_checkpoint
from scanellome_db.core import write_fasta
from scanellome_db.registry import migrate_bytes, refresh_json
from test_partial_collection import Client, BLOCKED

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("job_runner", ROOT / ".github/scripts/run_database.py")
runner = importlib.util.module_from_spec(spec)
spec.loader.exec_module(runner)


def copy_files(source, target):
    for path in source.rglob("*"):
        if path.is_file():
            dest = target / path.relative_to(source)
            dest.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(path, dest)


@pytest.fixture
def jobs(repo, tmp_path, monkeypatch):
    if not all(shutil.which(x) for x in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT unavailable")
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    actions.git(repo.root, "init", "-q", "-b", "dev")
    actions.git(repo.root, "add", ".")
    actions.git(repo.root, "-c", "user.name=Local", "-c", "user.email=test@example.invalid", "commit", "-qm", "initial")
    base = repo.revision()
    for key, value in dict(GITHUB_SHA=base, GITHUB_RUN_ID="128", GITHUB_ACTOR="qa",
                           GITHUB_ACTIONS="true", GITHUB_EVENT_NAME="workflow_dispatch",
                           GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_REF="refs/heads/dev",
                           GITHUB_WORKFLOW_REF=f"{actions.REPOSITORY}/{actions.WORKFLOW}@refs/heads/dev",
                           REQUEST_GENERA="beta", REQUEST_MODE="update", REQUEST_VERSION="2026.1",
                           REQUEST_THREADS="2", REQUEST_RECORDS="", REQUEST_SPECIES="").items():
        monkeypatch.setenv(key, value)

    def execute(stage, previous=None, attempt=1, tag="", mutate=None):
        job = tmp_path / (stage + tag)
        job.mkdir()
        work = job / "checkout"
        subprocess.run(["git", "clone", "-q", "--local", str(repo.root), str(work)], check=True)
        monkeypatch.chdir(work)
        output = job / "scanellome"
        if previous:
            copy_files(previous[0], output)
            monkeypatch.setenv("CHECKPOINT_SHA256", previous[1]["checkpoint_sha256"])
        monkeypatch.setenv("RUNNER_TEMP", str(job))
        monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(job / "summary"))
        monkeypatch.setenv("GITHUB_OUTPUT", str(job / "output"))
        monkeypatch.setenv("GITHUB_RUN_ATTEMPT", str(attempt))
        monkeypatch.setenv("UPDATE_STAGE", stage)
        # Use the simulated database request even when pytest itself runs in tests.yml.
        event = job / "event.json"
        inputs = {k: os.environ["REQUEST_" + k.upper()] for k in ("mode", "version", "genera")}
        event.write_text(json.dumps({"inputs": inputs}))
        monkeypatch.setenv("GITHUB_EVENT_PATH", str(event))
        if mutate:
            mutate(output, work)
        runner.run()
        result = dict(row.split("=", 1) for row in (job / "output").read_text().splitlines())
        if result.get("checkpoint"):
            assert not actions.git(work, "status", "--porcelain")
            assert not (output / "commit-files").exists()
        return output, result

    return execute


def forbidden(*args, **kwargs):
    raise AssertionError("A completed job should not be replayed")


@pytest.mark.parametrize("kind", ["records", "quarantine", "empty"])
def test_update_on_fresh_checkouts_with_retry(jobs, repo, tmp_path, monkeypatch, kind):
    def offline(source, genera, output, **kwargs):
        if kind != "records":
            return acquisition.collect(source, genera, output, client=Client(BLOCKED if kind == "quarantine" else {}))
        path = tmp_path / "offline.fasta"
        write_fasta(path, [("NZ123456", "ATG" + "CAA" * 598 + "TAA"),
                           ("NZ123458", "ATG" + "TAR" + "CAA" * 597 + "TAA")])
        return acquisition.import_fasta(source, "beta", path, output, orf1=True, host="Homo_sapiens")

    monkeypatch.setattr(candidate_cycle, "collect", offline)
    first = jobs("prepare")
    assert first[1]["checkpoint"] == "screened"
    assert "Records to classify" in (tmp_path / "prepare/summary").read_text()
    monkeypatch.setattr(candidate_cycle, "collect", forbidden)
    monkeypatch.setattr(pipeline, "screen", forbidden)
    with pytest.raises(ValueError, match="incomplete or have changed"):
        jobs("classify", first, tag="-broken", mutate=lambda out, _: (out / "screened/screen.json").unlink())
    with pytest.raises(ValueError, match="Reference data changed"):
        jobs("classify", first, tag="-drift", mutate=lambda _, w: (w / "src/accessions.tsv").write_text("bad"))
    second = jobs("classify", first, attempt=2)
    assert second[1]["checkpoint"] == "classified"
    assert "Proposed additions" in (tmp_path / "classify/summary").read_text()
    assert not (second[0] / "screened").exists()
    monkeypatch.setattr(candidate_cycle, "prepare_review", forbidden)
    with pytest.raises(ValueError, match="incomplete or have changed"):
        jobs("assemble", second, 2, tag="-bad", mutate=lambda out, _: (out / "review/run.json").write_text("{}"))
    with monkeypatch.context() as patch:
        def fail(*args, **kwargs):
            raise RuntimeError("Test failure during selection")
        patch.setattr(candidate_cycle, "_build_genus", fail)
        with pytest.raises(RuntimeError, match="No requested candidate"):
            jobs("assemble", second, 2, tag="-interrupted")
        assert not (tmp_path / "assemble-interrupted/output").exists()
    last, result = jobs("assemble", second, 3)
    assert result["persist_ready"] == "true"
    persist = tmp_path / "persist"
    subprocess.run(["git", "clone", "-q", "--local", str(repo.root), str(persist)], check=True)
    payload = tmp_path / "artifact"
    copy_files(last, payload)
    info = actions.finalize_candidates(persist, payload, restore=True)
    assert info["genera"] == ["Betatorquevirus"] and info["source_sha"] != repo.revision()
    db = persist / "candidates/Betatorquevirus"
    state = json.loads((db / "state.json").read_bytes())
    assert state["generation"] == 1
    assert state["parent_state_sha256"] is None
    if kind == "records":
        assert len(list((persist / "src").glob("db_Betatorquevirus*/*/NZ123456*.fasta"))) == 1
        assert "NZ123458" in (db / "review.tsv").read_text()
    if kind == "quarantine":
        assert all(a.split(".")[0] in (persist / "src/accessions.tsv").read_text() for a in BLOCKED)
    assert not actions.git(repo.root, "status", "--porcelain")


def test_manual_candidate_does_not_enter_download_pipeline(jobs, monkeypatch):
    monkeypatch.setattr(candidate_cycle, "collect", forbidden)
    monkeypatch.setenv("REQUEST_MODE", "representatives")
    _, result = jobs("prepare")
    assert result["persist_ready"] == "true" and "checkpoint" not in result


@pytest.mark.parametrize("invalid", ["origin", "base", "run", "future", "request", "digest", "unknown", "link"])
def test_checkpoint_is_bound_to_the_request_and_inventory(tmp_path, invalid):
    base = "a" * 40
    env = dict(GITHUB_SHA=base, GITHUB_RUN_ID="11", GITHUB_RUN_ATTEMPT="2")
    (tmp_path / "cycle-plan.json").write_text(json.dumps(dict(status="screened", base_commit=base)))
    args = [tmp_path, env, base, "screened", ["Betatorquevirus"], "2026.1", "4"]
    env["CHECKPOINT_SHA256"] = job_checkpoint.save(*args)
    if invalid == "origin":
        env["GITHUB_SHA"] = "b" * 40
    elif invalid == "base":
        args[2] = "c" * 40
    elif invalid == "run":
        env["GITHUB_RUN_ID"] = "12"
    elif invalid == "future":
        env["GITHUB_RUN_ATTEMPT"] = "1"
    elif invalid == "request":
        args[4] = ["Alphatorquevirus"]
    elif invalid == "digest":
        env["CHECKPOINT_SHA256"] = "0" * 64
    elif invalid == "unknown":
        (tmp_path / "extra").touch()
    else:
        (tmp_path / "link").symlink_to(tmp_path / "cycle-plan.json")
    with pytest.raises(ValueError):
        job_checkpoint.restore(*args)


def test_job_limits_and_permissions():
    jobs = yaml.safe_load((ROOT / ".github/workflows/database.yml").read_text())["jobs"]
    forward = jobs.pop("forward")
    assert forward["uses"] == "./.github/workflows/dev-dispatch.yml"
    assert forward["permissions"] == {"actions": "write"}
    assert {k: v["timeout-minutes"] for k, v in jobs.items()} == dict(
        database=360, classification=360, representatives=360, persist=20)
    assert [k for k, v in jobs.items() if v["permissions"]["contents"] == "write"] == ["persist"]
    for name in ("classification", "representatives", "persist"):
        assert "database" in jobs[name]["needs"]
        assert any("artifact-ids" in step.get("with", {}) for step in jobs[name]["steps"])
    assert "needs.representatives.result == 'skipped'" in jobs["persist"]["if"]
    assert "!cancelled()" in jobs["persist"]["if"]
    trees = yaml.safe_load((ROOT / ".github/workflows/candidate-tree-jobs.yml").read_text())["jobs"]
    assert trees["preview"]["timeout-minutes"] == 360 and trees["publish"]["timeout-minutes"] == 360


def test_stale_resume_stops_before_classification(jobs, monkeypatch, tmp_path):
    monkeypatch.setenv("GITHUB_ACTIONS", "true")
    monkeypatch.setattr(candidate_cycle, "collect", lambda source, genera, output, **kw:
                        acquisition.collect(source, genera, output, client=Client({})))
    first = jobs("prepare")
    monkeypatch.setattr(candidate_cycle, "prepare_review", forbidden)

    def advance(_, work):
        (work / "updated-code").write_text("new code")
        actions.git(work, "add", "updated-code")
        actions.git(work, "-c", "user.name=Local", "-c", "user.email=test@example.invalid",
                    "commit", "-qm", "advance")
        actions.git(work, "update-ref", "refs/remotes/origin/dev", "HEAD")
        actions.git(work, "checkout", "-q", "--detach", "HEAD^")

    with pytest.raises(ValueError, match="Processing baseline changed"):
        jobs("classify", first, mutate=advance)
    report = (tmp_path / "classify/summary").read_text()
    assert "new update" in report and "Re-run failed jobs" not in report


def test_new_reference_decisions_invalidate_screened_checkpoint(jobs, monkeypatch, tmp_path):
    monkeypatch.setattr(candidate_cycle, "collect", lambda source, genera, output, **kw:
                        acquisition.collect(source, genera, output, client=Client({})))
    first = jobs("prepare")
    monkeypatch.setattr(candidate_cycle, "prepare_review", forbidden)
    with pytest.raises(ValueError, match="Reference data changed"):
        jobs("classify", first, mutate=lambda _, work:
             (work / "config/reference_decisions.tsv").write_text("new policy\n"))
    report = (tmp_path / "classify/summary").read_text()
    assert "reference decisions" in report and "Re-run failed jobs" not in report


def test_reference_decisions_are_optional_and_bound_to_all_fingerprints(repo):
    from scanellome_db.config import source_fingerprint

    def fingerprints():
        return (source_fingerprint(repo.src), repo.metadata_fingerprint(),
                repo.metadata_fingerprint(include_annotations=False))

    path = repo.root / "config/reference_decisions.tsv"
    legacy = fingerprints()
    path.write_bytes(b"first\n")
    original = fingerprints()
    path.write_bytes(b"revised\n")
    assert all(len(set(values)) == 3 for values in zip(legacy, original, fingerprints()))
    path.unlink()
    assert fingerprints() == legacy
    path.symlink_to(repo.root / "config/curation.tsv")
    with pytest.raises(ValueError, match="symlink"):
        source_fingerprint(repo.src)
    with pytest.raises(ValueError, match="symlink"):
        repo.metadata_fingerprint()


def test_reference_decisions_refresh_the_interface_and_tests_only():
    root = ROOT / ".github/workflows"

    def triggers(filename):
        return yaml.load((root / filename).read_text(), Loader=yaml.BaseLoader)["on"]

    policy = "config/reference_decisions.tsv"
    paths = triggers("candidate-site.yml")["push"]["paths"]
    assert policy in paths and "scanellome_db/reference_decisions.py" in paths
    for event in ("push", "pull_request"):
        assert policy in triggers("tests.yml")[event]["paths"]
    assert policy not in triggers("database.yml")["push"]["paths"]


def test_failure_summary_points_to_checkpoint_without_echoing_raw_secrets(tmp_path, monkeypatch):
    path = tmp_path / "summary"
    for k, v in dict(GITHUB_STEP_SUMMARY=str(path), GITHUB_RUN_ID="125", GITHUB_RUN_ATTEMPT="2",
                     UPDATE_STAGE="classify", REQUEST_MODE="update").items():
        monkeypatch.setenv(k, v)
    runner.failure_summary(RuntimeError("transient failure with private-content"))
    summary = path.read_text()
    assert "private-content" not in summary
    assert "Re-run failed jobs" in summary and "screened checkpoint" in summary
    assert "scanellome-diagnostics-classification-125-2" in summary


def test_queued_update_uses_the_new_base_and_preserves_dispatch_identity(jobs, repo, monkeypatch, tmp_path):
    monkeypatch.setenv("GITHUB_ACTIONS", "true")
    monkeypatch.setattr(candidate_cycle, "collect", lambda source, genera, output, **kw:
                        acquisition.collect(source, genera, output, client=Client({})))
    origin = repo.revision()
    actions.git(repo.root, "-c", "user.name=Local", "-c", "user.email=test@example.invalid",
                "commit", "--allow-empty", "-qm", "previous update")
    base = repo.revision()
    assert base != origin
    first = jobs("prepare")
    assert first[1]["base_sha"] == base
    second = jobs("classify", first)
    last, result = jobs("assemble", second)
    assert result["persist_ready"] == "true"
    work = tmp_path / "persist"
    subprocess.run(["git", "clone", "-q", "--local", str(repo.root), str(work)], check=True)
    info = actions.finalize_candidates(work, last, restore=True)
    assert info["base_sha"] == base and info["origin_sha"] == origin


def test_update_checkpoints_only_contain_the_source_inventory(jobs, monkeypatch):
    def offline(source, genera, output, **kwargs):
        return acquisition.collect(source, genera, output, client=Client(BLOCKED))

    monkeypatch.setattr(candidate_cycle, "collect", offline)
    first = jobs("prepare")
    second = jobs("classify", first)
    for folder in (first[0], second[0]):
        compact = json.loads((folder / "input/download_inventory.json").read_bytes())
        assert compact["Betatorquevirus.quarantine.fasta"]["records"]
        assert not list((folder / "input").glob("*.fasta"))
    with pytest.raises(ValueError, match="incomplete or have changed"):
        jobs("assemble", second, tag="-changed", mutate=lambda out, _: (
            out / "input/download_inventory.json").write_text("{}"))
