"""Offline checks for the candidate tree workflow graph and retry behavior."""

from pathlib import Path
import re
import subprocess

import pytest
import yaml


def workflow(name):
    path = Path(__file__).parents[1] / ".github/workflows" / f"candidate-{name}.yml"
    return yaml.load(path.read_text(), Loader=yaml.BaseLoader)


MAIN = workflow("tree-jobs")
UNIT = workflow("iq-unit")
STAGE = workflow("iq-stage")


def test_plan_one_pair_per_unit_and_collect_successful_siblings():
    jobs = MAIN["jobs"]
    prepare, matrix, collect = (jobs[name] for name in ("prepare", "calculate", "preview"))
    assert "github.ref == 'refs/heads/dev'" in prepare["if"]
    assert "github.event.workflow_run.head_repository.full_name == github.repository" in workflow("trees")["jobs"]["forward"]["if"]
    current = next(s for s in prepare["steps"] if s.get("id") == "current")
    assert "workflow_dispatch" in current["if"] and "inputs.run_id == 'current'" in current["if"]
    assert "dual_jobs current" in current["run"] and "GH_TOKEN" not in current["env"]
    assert matrix["needs"] == "prepare"
    assert matrix["if"] == "needs.prepare.outputs.planned == 'true'"
    assert matrix["strategy"]["fail-fast"] == "false"
    assert "fromJSON(needs.prepare.outputs.matrix)" in matrix["strategy"]["matrix"]
    assert "uses" not in matrix and matrix["strategy"]["max-parallel"] == "4"
    assert "FastTree" in matrix["name"] and "FastTree" in workflow("trees")["run-name"]
    assert "dual_jobs collect --require-fasttree" in next(
        step["run"] for step in collect["steps"] if step.get("name") == "Build candidate tree previews")
    assert collect["needs"] == ["prepare", "calculate"]
    assert "needs.calculate.result == 'success'" in collect["if"]
    assert "needs.prepare.outputs.planned != 'true' && needs.calculate.result == 'skipped'" in collect["if"]
    pattern = next(s["with"]["pattern"] for s in collect["steps"] if "pattern" in s.get("with", {}))
    assert pattern == "candidate-pair-${{ needs.prepare.outputs.plan_id }}-*"
    assert "needs.preview.result == 'success'" in jobs["publish"]["if"]
    assert "needs.preview.outputs.publish_ready == 'true'" in jobs["publish"]["if"]


def test_fasttree_calculates_and_uploads_one_verified_pair_per_unit(tmp_path):
    job = MAIN["jobs"]["calculate"]
    steps = job["steps"]
    assert job["env"] == {"UNIT": "${{ matrix.unit }}", "DIGEST": "${{ matrix.digest }}"}
    assert job["concurrency"]["group"] == "candidate-fasttree-${{ matrix.digest }}"
    assert job["concurrency"]["cancel-in-progress"] == "false"
    guard, checkout, plan, identity, cache, run, upload = steps
    assert guard["env"]["PLAN_ID"] == plan["with"]["artifact-ids"] == "${{ needs.prepare.outputs.plan_id }}"
    assert checkout["with"]["ref"] == "${{ github.sha }}"
    assert "sha256sum --check" in identity["run"]
    assert "mafft fasttree" in identity["run"] and "iqtree" not in identity["run"]
    assert "scanellome-fasttree-v1-t4-$DIGEST-$key" in identity["run"]
    assert cache["with"]["path"] == run["env"]["SCANELLOME_IQ_CACHE"] == "${{ runner.temp }}/fasttree-cache"
    fake = tmp_path / ".venv/bin/python"
    fake.parent.mkdir(parents=True)
    fake.write_text('#!/bin/sh\necho "$@"\nexit "$RESULT"\n')
    fake.chmod(0o755)
    for status in (0, 2, 75):
        env = dict(RUNNER_TEMP=str(tmp_path), UNIT="alpha-whole", RESULT=str(status))
        result = subprocess.run(["bash", "-e"], input=run["run"], text=True, env=env,
                                cwd=tmp_path, capture_output=True)
        assert result.returncode == status
        assert result.stdout.strip() == (f"-m scanellome_db.dual_jobs fasttree --work {tmp_path}/task "
                                         f"--out {tmp_path}/pairs/alpha-whole --threads 4")
    assert "if" not in upload
    assert upload["with"]["overwrite"] == "true"
    assert upload["with"]["name"] == "candidate-pair-${{ needs.prepare.outputs.plan_id }}-${{ matrix.unit }}"


def test_public_iq_tree_still_has_two_independent_jobs_with_a_single_immutable_alignment():
    jobs = UNIT["jobs"]
    assert jobs["align"]["with"]["stage"] == "align"
    assert jobs["align"]["with"]["artifact_id"] == "${{ inputs.plan_id }}"
    for mol in ("nt", "aa"):
        job = jobs[mol]
        assert job["needs"] == "align"
        assert job["with"]["stage"] == mol
        assert job["with"]["artifact_id"] == "${{ needs.align.outputs.artifact_id }}"
        assert job["uses"] == jobs["align"]["uses"] == "./.github/workflows/candidate-iq-stage.yml"
    assert set(jobs["pair"]["needs"]) == {"align", "nt", "aa"}
    downloads = [s["with"] for s in jobs["pair"]["steps"] if "artifact-ids" in s.get("with", {})]
    assert {s["artifact-ids"] for s in downloads} == {
        "${{ needs." + name + ".outputs.artifact_id }}" for name in jobs["pair"]["needs"]
    }
    upload = jobs["pair"]["steps"][-1]["with"]
    assert upload["name"] == "candidate-pair-${{ inputs.plan_id }}-${{ inputs.unit }}"
    assert upload["overwrite"] == "true"


@pytest.mark.parametrize("name", ["publish", "publish_unclassified"])
def test_current_dev_publisher_is_selected_inside_the_pages_lock(name):
    job = MAIN["jobs"][name]
    assert job["concurrency"]["group"] == "publication-db-anellovirus"
    checkout = job["steps"][0]
    assert checkout["uses"].startswith("actions/checkout@")
    assert checkout["with"]["ref"] == "refs/heads/dev"
    assert checkout["with"]["fetch-depth"] == "0"
    assert "bash .github/scripts/publish_candidate_pages.sh" in job["steps"][-1]["run"]
    if name == "publish":
        download = job["steps"][1]["with"]
        assert download["artifact-ids"] == "${{ needs.preview.outputs.artifact_id }}"
        assert download["path"] == "${{ runner.temp }}/candidate-publish"


def test_read_only_calculations_with_pinned_actions_and_checked_downloads():
    for workflow_data in (MAIN, UNIT, STAGE):
        assert workflow_data["permissions"] == {"actions": "read", "contents": "read"}
        for name, job in workflow_data["jobs"].items():
            if workflow_data is MAIN and name == "publish_unclassified":
                assert job["permissions"] == {"contents": "write", "pages": "write"}
                assert "github.ref == 'refs/heads/dev'" in job["if"]
                assert "github.repository == 'Laubscher/Anelloviruses'" in job["if"]
                assert not any("download-artifact" in step.get("uses", "") for step in job["steps"])
            elif name != "publish":
                assert "write" not in job.get("permissions", {}).values()
            for step in job.get("steps", []):
                if "run" in step:
                    assert "${{" not in step["run"]
                    subprocess.run(["bash", "-n"], input=step["run"], text=True, check=True)
                    continue
                assert re.fullmatch(r"actions/[a-z/-]+@[a-f0-9]{40}", step["uses"])
                if step["uses"].startswith("actions/download-artifact@"):
                    assert step["with"]["digest-mismatch"] == "error"
                    assert step["with"]["github-token"] == "${{ github.token }}"
                if step["uses"].startswith("actions/checkout@"):
                    assert step["with"]["persist-credentials"] == "false"


@pytest.mark.parametrize("stage", ["align", "nt", "aa"])
@pytest.mark.parametrize("status", [0, 75, 2])
def test_stage_exit_codes_control_upload_and_checkpoint(tmp_path, stage, status):
    compute = STAGE["jobs"]["compute"]
    steps = compute["steps"]
    assert compute["timeout-minutes"] == "360"
    assert "320 * 60" in steps[0]["run"]
    run = next(s for s in steps if s.get("id") == "run")
    # A shell stub exposes the exact arguments. No runner, network or tools are used.
    fake = tmp_path / ".venv/bin/python"
    fake.parent.mkdir(parents=True)
    fake.write_text('#!/bin/sh\necho "$@"\nexit "$RESULT"\n')
    fake.chmod(0o755)
    output = tmp_path / "output"
    env = dict(GITHUB_OUTPUT=str(output), RUNNER_TEMP=str(tmp_path), STAGE=stage,
               RESULT=str(status), GITHUB_RUN_ID="12", GITHUB_RUN_ATTEMPT="3")
    result = subprocess.run(["bash", "-e"], input=run["run"], text=True, env=env,
                            cwd=tmp_path, capture_output=True)
    command = "align" if stage == "align" else f"infer --molecule {stage}"
    assert result.stdout.strip() == f"-m scanellome_db.dual_jobs {command} --work {tmp_path}/task"
    if status == 2:
        assert result.returncode == 2 and not output.exists()
        return
    assert result.returncode == 0
    assert output.read_text().strip() == ("suffix=done" if status == 0 else "suffix=partial-12-3")
    save, recovery, stop, upload = steps[-4:]
    assert "steps.run.outputs.suffix" in save["with"]["key"]
    assert recovery["if"] == stop["if"] == "startsWith(steps.run.outputs.suffix, 'partial-')"
    assert "exit 1" in stop["run"] and "Re-run failed jobs" in stop["run"]
    assert upload["if"] == "steps.run.outputs.suffix == 'done'"


def test_independent_genus_publications_do_not_share_artifact_names():
    import json
    from scanellome_db.config import GENERA, PRERELEASE_GENERA
    launch = workflow("iq-genera")
    assert set(launch["on"]) == {"workflow_dispatch"}
    job = launch["jobs"]["genera"]
    assert job["uses"] == "./.github/workflows/candidate-tree-jobs.yml"
    assert job["strategy"]["fail-fast"] == "false"
    assert "refs/heads/dev" in job["if"]
    assert job["with"] == {"genus": "${{ matrix.genus }}", "run_id": "current"}
    inputs = MAIN["on"]["workflow_call"]["inputs"]
    assert {name for name, spec in inputs.items() if spec["required"] == "true"} == set(job["with"])
    assert inputs["source_attempt"] == {"type": "string", "required": "false", "default": "0"}
    major, small, all_genera = map(json.loads, re.findall(r"'(\[.*?\])'", job["strategy"]["matrix"]["genus"]))
    assert major + small == all_genera
    assert tuple(GENERA[g] for g in all_genera) == PRERELEASE_GENERA
    for name, data in MAIN["jobs"].items():
        selector = "needs.prepare.outputs.plan_id" if name == "calculate" else "inputs.genus"
        for step in data.get("steps", []):
            if step.get("uses", "").startswith("actions/upload-artifact@"):
                assert selector in step["with"]["name"]
