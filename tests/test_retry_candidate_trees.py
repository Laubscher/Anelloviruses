"""Exercise the retry controller without credentials or network access."""
import importlib.util
from pathlib import Path
import subprocess
from unittest.mock import Mock
from urllib.parse import parse_qs, urlsplit

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1] / ".github"
SPEC = importlib.util.spec_from_file_location("retry", ROOT / "scripts/retry_candidate_trees.py")
retry = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(retry)


def test_trigger_and_permissions():
    def workflow(name):
        return yaml.load((ROOT / "workflows" / name).read_text(), Loader=yaml.BaseLoader)

    data = workflow("retry-candidate-iq.yml")
    trigger = data["on"]["workflow_run"]
    assert set(trigger["workflows"]) == {workflow(Path(f).name)["name"] for f in retry.WORKFLOWS}
    assert trigger["branches"] == ["dev"] and trigger["types"] == ["completed"]
    assert data["on"]["workflow_dispatch"]["inputs"]["dry_run"]["default"] == "true"
    assert data["permissions"] == {}
    job = data["jobs"]["resume"]
    assert job["permissions"] == {"contents": "read", "actions": "write"}
    assert "repository.default_branch" in job["if"]
    assert job["steps"][0]["with"]["ref"] == "${{ github.sha }}"
    assert job["steps"][0]["with"]["persist-credentials"] == "false"
    assert data["concurrency"]["cancel-in-progress"] == "false"
    steps = workflow("candidate-iq-stage.yml")["jobs"]["compute"]["steps"]
    assert any(s["name"] == retry.PAUSE_STEP for s in steps if "name" in s)


@pytest.fixture
def source(monkeypatch):
    run = dict(id=123, run_attempt=2, head_sha="a"*40, head_branch="dev", event="workflow_dispatch",
               head_repository={"full_name": retry.REPO}, path=".github/workflows/candidate-trees.yml",
               status="completed", conclusion="failure")
    jobs = [dict(name="ordinary", conclusion="success")] * 99 + [dict(conclusion="skipped")]
    copies, caches, sent = [], [], []
    for i, (stage, label) in enumerate((("nt", "nucleotides"), ("aa", "proteins"))):
        unit = "gammatorquevirus-group-b"
        name = ("trees / " if i else "") + f"{unit} / IQ-TREE 2 {label} / {stage}"
        jobs.append(dict(name=name, run_attempt=2, conclusion="failure", steps=[
            dict(name="Run one stage within its own budget", conclusion="success"),
            dict(name=retry.PAUSE_STEP, conclusion="failure")]))
        copies.append(dict(name=f"candidate-paused-{unit}-{stage}-2", expired=False, size_in_bytes=100))
        key = f"scanellome-dual-v1-{stage}-" + "a"*64 + "-" + "b"*64 + "-partial-123-2"
        caches.append(dict(key=key, ref="refs/heads/dev", size_in_bytes=100))
    jobs[:] = [dict(job, id=i) for i, job in enumerate(jobs)]
    data = dict(run=run, jobs=jobs, copies=copies, caches=caches, sent=sent)

    def fake(path, method="GET"):
        if method == "POST":
            sent.append(path)
            return {}
        if path == "runs/123":
            return dict(run)
        if path.startswith("runs/123/jobs?filter=latest&"):
            items, field = jobs, "jobs"
        elif path.startswith("runs/123/artifacts?"):
            items, field = copies, "artifacts"
        else:
            assert path.startswith("caches?ref=refs%2Fheads%2Fdev&key=scanellome-dual-v1-")
            items, field = caches, "actions_caches"
        query = parse_qs(urlsplit(path).query)
        page, size = int(query["page"][0]), int(query["per_page"][0])
        if field == "jobs":
            assert size <= 25
        return {field: items[size*(page-1):size*page], "total_count": len(items)}

    monkeypatch.setattr(retry, "api", fake)
    return data


def test_one_retry_for_all_paused_units(source):
    assert "Dry run" in retry.resume(123)
    assert not source["sent"]
    retry.resume(123, 2, dry_run=False)
    assert source["sent"] == ["runs/123/rerun-failed-jobs"]


@pytest.mark.parametrize("change", [
    dict(status="in_progress"), dict(conclusion="cancelled"), dict(conclusion="success"),
    dict(head_branch="main"), dict(head_repository={"full_name":"someone/fork"}),
    dict(head_repository=None), dict(event="pull_request"), dict(run_attempt=6),
    dict(path=".github/workflows/prerelease-genus.yml"), dict(path=".github/workflows/public-iq.yml"),
])
def test_never_retry_an_unrelated_or_finished_run(source, change):
    source["run"].update(change)
    retry.resume(123, dry_run=False)
    assert not source["sent"]


@pytest.mark.parametrize("reason", [
    "mixed", "cancelled", "expired", "missing", "wrong_attempt", "other_ref", "stale",
    "alignment", "evicted", "no_failure", "other_failure", "hard_timeout",
])
def test_refuse_unverified_pauses(source, reason):
    failed = source["jobs"][-1]
    if reason == "mixed":
        source["jobs"].append(dict(id=12345, name="publish", conclusion="failure"))
    elif reason == "cancelled":
        failed["conclusion"] = "cancelled"
    elif reason == "expired":
        source["copies"][1]["expired"] = True
    elif reason == "missing":
        source["copies"].clear()
    elif reason == "wrong_attempt":
        source["caches"][0]["key"] += "1"
    elif reason == "other_ref":
        source["caches"][1]["ref"] = "refs/heads/main"
    elif reason == "alignment":
        failed["name"] = "gammatorquevirus-group-b / Shared MAFFT / align"
    elif reason == "evicted":
        source["caches"].pop()
    elif reason == "no_failure":
        del source["jobs"][-2:]
    elif reason == "other_failure":
        failed["steps"][1]["name"] = "Unexpected error"
    elif reason == "hard_timeout":
        failed["conclusion"] = "timed_out"
    retry.resume(123, 1 if reason == "stale" else 2, dry_run=False)
    assert not source["sent"]


def test_already_retried_between_checks(monkeypatch, source):
    send = retry.api
    reads = []

    def other_retry(path, method="GET"):
        if path == "runs/123":
            reads.append(path)
            if len(reads) == 2:
                source["run"]["run_attempt"] += 1
        return send(path, method)
    monkeypatch.setattr(retry, "api", other_retry)
    retry.resume(123, 2, dry_run=False)
    assert len(reads) == 2 and not source["sent"]


def gh_error(status):
    return subprocess.CalledProcessError(1, ["gh"], stderr=f"gh: Server Error (HTTP {status})".encode())


@pytest.mark.parametrize("error", [
    gh_error(500), gh_error(502), gh_error(503), gh_error(504),
    subprocess.TimeoutExpired(["gh"], 25), b'{"jobs":',
])
def test_retry_only_the_interrupted_job_page(monkeypatch, error):
    first = b'{"total_count":26,"jobs":[' + b",".join(
        b'{"id":%d}' % i for i in range(25)
    ) + b']}'
    calls = Mock(side_effect=[first, error, b'{"total_count":26,"jobs":[{"id":25}]}'])
    sleep = Mock()
    monkeypatch.setattr(subprocess, "check_output", calls)
    monkeypatch.setattr(retry.time, "sleep", sleep)
    jobs = list(retry.pages("runs/123/jobs?filter=latest", "jobs"))
    assert [j["id"] for j in jobs] == list(range(26))
    assert calls.call_count == 3
    assert calls.call_args_list[1] == calls.call_args_list[2]
    sleep.assert_called_once_with(2)


@pytest.mark.parametrize("method,status,requests", [
    ("GET", 502, 4), ("GET", 403, 1), ("GET", 404, 1), ("POST", 502, 1)
])
def test_bounded_reads_and_single_write(monkeypatch, method, status, requests):
    calls = Mock(side_effect=gh_error(status))
    sleep = Mock()
    monkeypatch.setattr(subprocess, "check_output", calls)
    monkeypatch.setattr(retry.time, "sleep", sleep)
    with pytest.raises(RuntimeError, match=f"HTTP {status}"):
        retry.api("runs/123" if method == "GET" else "runs/123/rerun-failed-jobs", method)
    assert calls.call_count == requests
    assert [c.args[0] for c in sleep.call_args_list] == [2, 4, 8][:requests-1]


def test_incomplete_inventory_cannot_request_a_retry(monkeypatch, source):
    # One duplicate on the last page could hide a real failure.
    source["jobs"][-1]["id"] = source["jobs"][0]["id"]
    with pytest.raises(RuntimeError, match="job list"):
        retry.resume(123, 2, dry_run=False)
    assert not source["sent"]
