"""Offline guard checks for rebuilding candidate trees after Ignore or Restore."""

import ast
import re

from test_dual_workflows import MAIN, workflow


def test_ignore_changes_select_only_affected_genera_with_read_only_checkout():
    data = workflow("iq-ignored")
    assert data["on"] == {"push": {"branches": ["dev"], "paths": [".github/requests/review-ignored/*/*.json"]}}
    assert data["permissions"] == {"contents": "read", "actions": "read"}
    job = data["jobs"]["select"]
    assert "github.repository == 'Laubscher/Anelloviruses'" in job["if"]
    assert "refs/heads/dev" in job["if"] and "!github.event.deleted" in job["if"]
    assert "permissions" not in job
    checkout, step = job["steps"]
    assert re.fullmatch(r"actions/checkout@[a-f0-9]{40}", checkout["uses"])
    assert checkout["with"] == {"ref": "${{ github.sha }}", "fetch-depth": "0", "persist-credentials": "false"}
    assert step["env"] == {"BEFORE": "${{ github.event.before }}"}
    assert "${{" not in step["run"]
    ast.parse(step["run"].split("\n", 1)[1].rsplit("\nPY", 1)[0])
    assert 'changed_genera(Path.cwd(), os.environ["BEFORE"])' in step["run"]
    assert job["outputs"]["genera"] == "${{ steps.changed.outputs.genera }}"


def test_ignore_only_push_skips_empty_matrix_and_uses_current_snapshot():
    job = workflow("iq-ignored")["jobs"]["rebuild"]
    assert job["needs"] == "select"
    assert "needs.select.outputs.genera != '[]'" in job["if"]
    assert "needs.select.outputs.genera != ''" in job["if"]
    assert job["strategy"]["matrix"]["genus"] == "${{ fromJSON(needs.select.outputs.genera) }}"
    assert job["strategy"]["fail-fast"] == "false"
    assert job["uses"] == "./.github/workflows/candidate-tree-jobs.yml"
    assert job["with"] == {"run_id": "current", "genus": "${{ matrix.genus }}"}
    assert "push" not in workflow("trees")["on"] and set(MAIN["on"]) == {"workflow_call"}
    prepare = MAIN["jobs"]["prepare"]
    assert "github.event_name == 'push' && github.ref == 'refs/heads/dev' && inputs.run_id == 'current'" in prepare["if"]
    guards = {step["id"]: step.get("if") for step in prepare["steps"] if "id" in step}
    assert "github.event_name == 'push'" in guards["current"] and "inputs.run_id == 'current'" in guards["current"]
    assert guards["input"] == "inputs.run_id != 'current'"
