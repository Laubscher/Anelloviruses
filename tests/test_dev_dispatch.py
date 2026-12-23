"""Exercise the actual dev dispatch script offline, including both default branches."""

import json
import os
from pathlib import Path
import subprocess

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[1] / ".github/workflows"
REPO = "Laubscher/Anelloviruses"
TREES = "candidate-trees.yml"
ROUTES = {
    "database.yml": ("database", dict(mode="representatives", genera="beta gamma",
        version="", records="ID1 ID2", species="name with 'quotes' and $HOME",
        withdrawal_reason="manual_withdrawal", threads="4")),
    "candidate-annotations.yml": ("annotate", {"genera": "alpha beta"}),
    "candidate-site.yml": ("publish", {"specimens": "missing"}),
    TREES: ("trees", {"run_id": "345", "genus": "all", "source_attempt": "2"}),
    "candidate-iq-genera.yml": ("genera", {"scope": "major"}),
    "iqtree-all.yml": ("tree", dict(genus="gamma", molecule="nt", publish="false", fresh="true")),
    "iqtree-representatives.yml": ("tree", dict(genus="beta", molecule="both", publish="true", fresh="false")),
}


def read(file):
    return yaml.load((ROOT / file).read_text(), Loader=yaml.BaseLoader)


ROUTER = read("dev-dispatch.yml")
DISPATCH = ROUTER["jobs"]["dispatch"]


def request(tmp_path, target, payload, event="workflow_dispatch", branch="main", *, reject=False):
    gh = tmp_path / "gh"
    gh.write_text("""#!/bin/bash
set -eu
[[ ! -e request ]]
printf '%s\\n' "$@" > args
cat > request
echo '{"workflow_run_id":887}'
""")
    gh.chmod(0o755)
    (tmp_path / "event").write_text(json.dumps(payload))
    env = dict(PATH=f"{tmp_path}:{os.environ['PATH']}", GITHUB_REPOSITORY=REPO,
               GITHUB_EVENT_NAME=event, GITHUB_REF="refs/heads/" + branch,
               GITHUB_SERVER_URL="https://github.com", GITHUB_ACTOR="Tester",
               GITHUB_STEP_SUMMARY="summary", GITHUB_EVENT_PATH="event", TARGET=target)
    result = subprocess.run(["bash", "-e", "-o", "pipefail"], cwd=tmp_path, env=env,
                            input=DISPATCH["steps"][0]["run"], text=True, capture_output=True)
    if reject:
        assert result.returncode and not (tmp_path / "request").exists()
        return
    assert result.returncode == 0, result.stderr
    args = (tmp_path / "args").read_text().splitlines()
    assert args[:3] == ["api", "--method", "POST"]
    assert args[-3:] == [f"repos/{REPO}/actions/workflows/{target}/dispatches", "--input", "-"]
    assert f"https://github.com/{REPO}/actions/runs/887" in (tmp_path / "summary").read_text()
    return json.loads((tmp_path / "request").read_text())


def test_router_has_no_repository_checkout_or_write_permission():
    assert set(ROUTER["on"]) == {"workflow_call"}
    assert ROUTER["permissions"] == {}
    assert DISPATCH["permissions"] == {"actions": "write"}
    assert f"github.repository == '{REPO}'" in DISPATCH["if"]
    step, = DISPATCH["steps"]
    assert step["env"] == {"GH_TOKEN": "${{ github.token }}", "TARGET": "${{ inputs.target }}"}
    assert "uses" not in step and "${{" not in step["run"]
    assert "forward" not in read("public-iq.yml")["jobs"]


@pytest.mark.parametrize("file", ROUTES)
def test_main_dispatches_once_and_preserves_inputs(tmp_path, file):
    worker, values = ROUTES[file]
    data = read(file)
    assert set((data["on"]["workflow_dispatch"] or {}).get("inputs", {})) == set(values)
    forward = data["jobs"]["forward"]
    assert forward["permissions"] == {"actions": "write"}
    assert forward["uses"] == "./.github/workflows/dev-dispatch.yml"
    assert forward["with"] == {"target": file}
    assert f"github.repository == '{REPO}'" in forward["if"]
    assert "github.event_name == 'workflow_dispatch' && github.ref == 'refs/heads/main'" in forward["if"]
    assert "github.ref == 'refs/heads/dev'" in data["jobs"][worker]["if"]
    payload = {"inputs": values} if values else {}
    assert request(tmp_path, file, payload) == {"ref": "dev", "inputs": values}


@pytest.mark.parametrize("target,branch", [("database.yml", "dev"), (TREES, "dev"),
    (TREES, "topic"), ("prerelease-genus.yml", "main"), ("public-iq.yml", "main")])
def test_no_loop_or_public_target(tmp_path, target, branch):
    request(tmp_path, target, {}, branch=branch, reject=True)


def producer(**updates):
    run = dict(head_repository={"full_name": REPO}, head_branch="dev", status="completed",
               conclusion="success", event="push", path=".github/workflows/database.yml",
               id=50798609243, run_attempt=3)
    return {"workflow_run": {**run, **updates}}


@pytest.mark.parametrize("default", ["main", "dev"])
@pytest.mark.parametrize("origin", ["database.yml", "candidate-annotations.yml"])
@pytest.mark.parametrize("event", ["push", "workflow_dispatch"])
def test_exact_producer_relay(tmp_path, default, origin, event):
    jobs = read(TREES)["jobs"]
    trees = jobs["trees"]
    assert trees["uses"] == "./.github/workflows/candidate-tree-jobs.yml"
    assert "github.event_name == 'workflow_dispatch' && github.ref == 'refs/heads/dev'" in trees["if"]
    assert trees["with"] == {"run_id": "${{ inputs.run_id }}", "genus": "${{ inputs.genus }}",
                             "source_attempt": "${{ inputs.source_attempt || '0' }}"}
    assert "github.event_name == 'workflow_run'" in jobs["forward"]["if"]
    assert f"github.ref == 'refs/heads/{default}'" in jobs["forward"]["if"]
    data = producer(event=event, path=f".github/workflows/{origin}")
    assert request(tmp_path, TREES, data, "workflow_run", default) == {
        "ref": "dev", "inputs": {"run_id": "50798609243", "source_attempt": "3", "genus": "all"}}


@pytest.mark.parametrize("change", [
    {"head_branch": "main"}, {"head_repository": {"full_name": "fork/repo"}},
    {"path": ".github/workflows/candidate-trees.yml"}, {"conclusion": "failure"},
    {"status": "in_progress"}, {"event": "pull_request"}, {"id": 0},
    {"run_attempt": -1}, {"run_attempt": None}, {"run_attempt": 1.5},
])
def test_untrusted_or_incomplete_source_is_rejected(tmp_path, change):
    request(tmp_path, TREES, producer(**change), "workflow_run", reject=True)
