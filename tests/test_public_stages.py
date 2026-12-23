"""No Actions calls or task submissions. Simulate producers, dispatches and earlier runs."""
import json
import os
from pathlib import Path
import subprocess
from unittest.mock import Mock

import pytest
import yaml

from scanellome_db import public_stages as stages

ROOT = Path(__file__).parents[1] / ".github/workflows"
UNIT = "public-gammatorquevirus_2026.1"


def workflow(name):
    return yaml.load((ROOT / (name + ".yml")).read_text(), Loader=yaml.BaseLoader)


def producer(run_id=51, **kwargs):
    data = dict(id=run_id, run_attempt=5, head_branch="main", head_repository={"full_name": stages.REPO},
                head_sha="a"*40, conclusion=None, status="in_progress", event="workflow_dispatch",
                display_title="Public IQ-TREE / gamma", path=stages.PARENT)
    return dict(data, **kwargs)


def artifact(artifact_id, stage, run_id=51, **kwargs):
    data = dict(id=artifact_id, name=f"candidate-{stage}-{UNIT}-4", size_in_bytes=50, expired=False,
                workflow_run=dict(id=run_id, head_sha="a"*40, head_branch="main", repository_id=1,
                                  head_repository_id=1))
    return dict(data, **kwargs)


@pytest.fixture
def api():
    run = producer()
    align = artifact(22, "align", name=f"candidate-align-{UNIT}-1")
    tree = artifact(23, "nt")
    data = {"/actions/runs/51": run, "/actions/artifacts/22": align, "/actions/artifacts/23": tree,
            "/actions/runs/51/jobs?filter=latest&per_page=100&page=1": dict(total_count=3, jobs=[
                dict(name="Public trees / Shared MAFFT / align", conclusion="success"),
                dict(name="Public trees / IQ-TREE 2 nucleotides / nt", conclusion="success"),
                dict(name="Public trees / IQ-TREE 2 proteins / aa", conclusion=None)]),
            "/actions/runs/51/artifacts?per_page=100&page=1": dict(total_count=3, artifacts=[
                align, tree, artifact(24, "paused", name=f"candidate-paused-{UNIT}-aa-4")])}

    def read(path):
        if path.startswith("/actions/workflows/public-iq.yml/runs?branch=main&event=workflow_dispatch"):
            return dict(workflow_runs=[run, producer(50, status="completed")])
        return data[path]

    return Mock(request=read, data=data)


def test_installation_finds_only_earlier_finished_nt(api):
    expected = dict(genus="gamma", molecule="nt", parent="51", alignment="22", result="23")
    assert stages.discover(api, "") == [expected]
    assert stages.discover(api, "51") == [expected]
    stages.verify(api, UNIT, dict(GENUS="gamma", MOLECULE="nt", PARENT="51", ALIGNMENT="22",
                                  RESULT_RUN="51", RESULT="23"), result=True)


@pytest.mark.parametrize("reason", ["expired", "empty", "no_success", "two_alignments", "wrong_unit",
                                     "both_done", "checkpoint"])
def test_never_mistake_a_partial_or_unrelated_artifact_for_a_result(api, reason):
    artifacts = api.data["/actions/runs/51/artifacts?per_page=100&page=1"]["artifacts"]
    jobs = api.data["/actions/runs/51/jobs?filter=latest&per_page=100&page=1"]["jobs"]
    if reason == "expired":
        artifacts[1]["expired"] = True
    elif reason == "empty":
        artifacts[1]["size_in_bytes"] = 0
    elif reason == "no_success":
        jobs[1]["conclusion"] = "failure"
    elif reason == "two_alignments":
        artifacts.append(artifact(26, "align"))
    elif reason == "wrong_unit":
        artifacts[1]["name"] = "candidate-nt-public-gammatorquevirus_2025.3-4"
    elif reason == "both_done":
        jobs[2]["conclusion"] = "success"
        artifacts.append(artifact(26, "aa"))
    else:
        artifacts.pop(1)
    assert not stages.discover(api, "51")


@pytest.mark.parametrize("reason", ["dev", "candidate", "fork", "cancelled", "wrong_genus", "id"])
def test_no_other_source(api, reason):
    run = api.data["/actions/runs/51"]
    run.update({"dev": dict(head_branch="dev"), "candidate": dict(path=".github/workflows/candidate-trees.yml"),
                "fork": dict(head_repository={"full_name": "someone/fork"}), "cancelled": dict(conclusion="cancelled"),
                "wrong_genus": dict(display_title="Public IQ-TREE / unknown"), "id": dict(id=52)}[reason])
    with pytest.raises(ValueError):
        stages.discover(api, "51")


@pytest.mark.parametrize("molecule", ["nt", "aa"])
@pytest.mark.parametrize("release", [False, True])
def test_independent_results_bind_to_exact_main_artifacts(api, molecule, release):
    if release:
        api.data["/actions/runs/51"].update(path=stages.RELEASE, event="push")
    api.data["/actions/runs/75"] = producer(75, path=stages.CHILD,
                                          display_title=f"Public IQ-TREE / gamma / {molecule} / 51 / 22")
    result = api.data["/actions/artifacts/37"] = artifact(37, molecule, 75)
    env = dict(GENUS="gamma", MOLECULE=molecule, PARENT="51", ALIGNMENT="22", RESULT_RUN="75", RESULT="37")
    stages.verify(api, UNIT, env)
    stages.verify(api, UNIT, env, result=True)
    for change in (dict(MOLECULE="../"), dict(RESULT_RUN="51"), dict(PARENT=""),
                   dict(ALIGNMENT="0"), dict(RESULT="22")):
        with pytest.raises(ValueError):
            stages.verify(api, UNIT, dict(env, **change), result=True)
    result["workflow_run"]["head_sha"] = "b"*40
    with pytest.raises(ValueError):
        stages.verify(api, UNIT, env, result=True)


@pytest.mark.parametrize("molecule", ["nt", "aa"])
def test_launcher_dispatches_only_main(tmp_path, molecule):
    step, = workflow("public-iq")["jobs"]["launch"]["steps"]
    gh = tmp_path / "gh"
    gh.write_text('#!/bin/bash\nset -eu\nprintf "%s\\n" "$@" > args\ncat > event\necho \'{"workflow_run_id":75}\'\n')
    gh.chmod(0o755)
    env = dict(os.environ, PATH=f"{tmp_path}:{os.environ['PATH']}", GENUS="alpha", MOLECULE=molecule,
               ALIGNMENT="123", GITHUB_RUN_ID="567", GITHUB_REPOSITORY=stages.REPO,
               GITHUB_SERVER_URL="https://github.com", GITHUB_STEP_SUMMARY="summary")
    for branch in ("dev", "main"):
        proc = subprocess.run(["bash", "-e", "-o", "pipefail"], text=True, input=step["run"], cwd=tmp_path,
                              env=dict(env, GITHUB_REF="refs/heads/" + branch))
        if branch == "dev":
            assert proc.returncode and not (tmp_path / "event").exists()
            continue
        assert not proc.returncode
        assert "public-molecule.yml/dispatches" in (tmp_path / "args").read_text()
        assert json.loads((tmp_path / "event").read_text()) == dict(
            ref="main", inputs=dict(genus="alpha", molecule=molecule, alignment="123", parent="567"))


def test_public_installation_is_read_only_for_actions():
    recover = workflow("public-recovery")
    assert recover["on"]["push"] == dict(branches=["main"], paths=[".github/workflows/public-recovery.yml"])
    assert recover["on"]["workflow_run"]["branches"] == ["main"]
    assert recover["jobs"]["publish"]["uses"].endswith("/public-stage-publish.yml")
    for name in ("public-recovery", "public-molecule", "public-stage-publish"):
        jobs = workflow(name)["jobs"]
        for job in jobs.values():
            if "needs" not in job:
                assert "refs/heads/main" in job["if"]
            assert job.get("permissions", {}).get("actions") != "write"
            for step in job.get("steps", []):
                if "run" in step:
                    assert "${{" not in step["run"]
                    subprocess.run(["bash", "-n"], text=True, input=step["run"], check=True)
                if "download-artifact" in step.get("uses", ""):
                    assert step["with"]["digest-mismatch"] == "error"
                    assert step["with"]["run-id"] and step["with"]["artifact-ids"]
    assert set(workflow("public-molecule")["on"]) == {"workflow_dispatch"}
    assert workflow("public-molecule")["jobs"]["publish"]["needs"] == "infer"
    assert workflow("public-molecule")["jobs"]["infer"]["with"]["source_run_id"] == "${{ inputs.parent }}"
