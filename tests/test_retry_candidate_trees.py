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
    assert set(trigger["branches"]) == {b for b, _ in retry.WORKFLOWS.values()} == {"dev", "main"}
    assert trigger["types"] == ["completed"]
    choices = workflow("public-iq.yml")["on"]["workflow_dispatch"]["inputs"]["genus"]["options"]
    assert set(choices) == retry.PUBLIC_GENERA
    assert data["on"]["workflow_dispatch"]["inputs"]["dry_run"]["default"] == "true"
    assert data["permissions"] == {}
    job = data["jobs"]["resume"]
    assert job["permissions"] == {"contents": "read", "actions": "write"}
    assert "repository.default_branch" in job["if"]
    assert "github.ref == 'refs/heads/main'" in job["if"]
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
            assert path.startswith("caches?ref=refs%2Fheads%2F" + run["head_branch"] + "&key=scanellome-dual-v1-")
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


def public_run(source, alias="gamma", suffix="_2026.1", *, release=False):
    source["run"].update(head_branch="main", event="push" if release else "workflow_dispatch",
                         path=".github/workflows/" + ("prerelease-genus.yml" if release else "public-iq.yml"),
                         display_title="Publish tagged trees" if release else "Public IQ-TREE / " + alias)
    tag = f"public-{alias}torquevirus{suffix}"
    for job, copy, cache in zip(source["jobs"][-2:], source["copies"], source["caches"]):
        prefix = f"Public IQ-TREE / {alias} / " if release else ""
        job["name"] = prefix + "Public trees / IQ-TREE 2 " + job["name"].split("IQ-TREE 2 ")[1]
        copy["name"] = copy["name"].replace("gammatorquevirus-group-b", tag)
        cache["ref"] = "refs/heads/main"
    source["copies"].append(dict(name=f"candidate-align-{tag}-1", expired=False, size_in_bytes=40))


@pytest.mark.parametrize("alias,suffix", [("alpha", "_2026.1"), ("beta", "_2026.1"),
                                          ("gamma", "_2026.1"), ("lamed", ""), ("he", "_2022.0")])
@pytest.mark.parametrize("release", [False, True])
def test_resume_public_pair(source, alias, suffix, release):
    public_run(source, alias, suffix, release=release)
    assert "Dry run" in retry.resume(123)
    assert not source["sent"]
    retry.resume(123, 2, dry_run=False)
    assert source["sent"] == ["runs/123/rerun-failed-jobs"]


def test_public_reuses_alignment_and_completed_protein_from_first_attempt(source):
    public_run(source)
    source["jobs"][-1].update(conclusion="success", run_attempt=1)
    source["copies"][1]["name"] = "candidate-aa-public-gammatorquevirus_2026.1-1"
    source["caches"][1]["key"] = source["caches"][1]["key"].replace("partial-123-2", "partial-123-1")
    retry.resume(123, 2, dry_run=False)
    assert source["sent"] == ["runs/123/rerun-failed-jobs"]


def test_two_public_genera_same_stage_one_request(source):
    public_run(source, release=True)
    first = source["jobs"][-2]
    source["jobs"][-1]["name"] = first["name"].replace("gamma", "beta")
    source["copies"][1]["name"] = source["copies"][0]["name"].replace("gamma", "beta")
    source["copies"].append(dict(source["copies"][-1], name="candidate-align-public-betatorquevirus_2026.1-1"))
    source["caches"][1]["key"] = source["caches"][0]["key"].replace("a"*64, "c"*64)
    retry.resume(123, 2, dry_run=False)
    assert source["sent"] == ["runs/123/rerun-failed-jobs"]


@pytest.mark.parametrize("reason", [
    "unknown_genus", "invalid_title", "publication_error", "wrong_cache", "old_pause", "missing_align",
    "wrong_tag", "conflicting_tags", "expired", "candidate", "wrong_workflow", "wrong_branch", "old_event",
    "bad_step", "dispatched_release", "missing_prefix", "extra_prefix", "missing_cache", "limit_reached",
])
def test_public_does_not_retry_unverified_runs(source, reason):
    public_run(source, release=reason == "missing_prefix")
    run, copies, jobs = source["run"], source["copies"], source["jobs"]
    if reason == "unknown_genus":
        run["display_title"] = "Public IQ-TREE / other"
    elif reason == "invalid_title":
        run["display_title"] = "Public IQ-TREE / beta"
    elif reason == "publication_error":
        jobs.append(dict(id=888, name="Verify and publish both public trees", conclusion="failure"))
    elif reason == "wrong_cache":
        source["caches"][0]["ref"] = "refs/heads/dev"
    elif reason == "old_pause":
        copies[0]["name"] = copies[0]["name"][:-1] + "1"
    elif reason == "missing_align":
        copies.pop()
    elif reason in ("wrong_tag", "conflicting_tags"):
        copies[0]["name"] = copies[0]["name"].replace("2026.1", "2025.2")
        if reason == "conflicting_tags":
            copies.append(dict(copies[-1], name="candidate-align-public-gammatorquevirus_2025.2-1"))
    elif reason == "expired":
        copies[0]["expired"] = True
    elif reason == "candidate":
        jobs[-1]["name"] = "gamma / IQ-TREE 2 proteins / aa"
    elif reason == "wrong_workflow":
        run["path"] = ".github/workflows/candidate-trees.yml"
    elif reason == "wrong_branch":
        run["head_branch"] = "dev"
    elif reason == "bad_step":
        jobs[-1]["steps"][-1]["name"] = "Run one stage within its own budget"
    elif reason == "dispatched_release":
        run["path"] = ".github/workflows/prerelease-genus.yml"
    elif reason == "missing_prefix":
        jobs[-1]["name"] = "Public trees / IQ-TREE 2 proteins / aa"
    elif reason == "extra_prefix":
        jobs[-1]["name"] = "Public IQ-TREE / gamma / " + jobs[-1]["name"]
    elif reason == "missing_cache":
        source["caches"].pop()
    elif reason == "limit_reached":
        run["run_attempt"] = 21
        assert not retry.eligible(run, 123, 21)
    retry.resume(123, 1 if reason == "old_event" else run["run_attempt"], dry_run=False)
    assert not source["sent"]


def set_attempt(source, attempt):
    source["run"]["run_attempt"] = attempt
    for row in source["jobs"]:
        if row["conclusion"] == "failure":
            row["run_attempt"] = attempt
    for row in source["copies"]:
        if row["name"].startswith("candidate-paused-"):
            row["name"] = row["name"].rsplit("-", 1)[0] + "-" + str(attempt)
    for row in source["caches"]:
        row["key"] = row["key"].rsplit("-", 1)[0] + "-" + str(attempt)


@pytest.mark.parametrize("public,attempt,limit", [
    (False, 5, 5), (False, 6, 5), (True, 6, 20), (True, 20, 20), (True, 21, 20)
])
def test_existing_run_limits_are_branch_specific(source, public, attempt, limit):
    if public:
        public_run(source)
    set_attempt(source, attempt)
    result = retry.resume(123, attempt, dry_run=False)
    if attempt <= limit:
        assert source["sent"] == ["runs/123/rerun-failed-jobs"]
        assert f"{attempt}/{limit}" in result
    else:
        assert not source["sent"]


def molecule_run(source, monkeypatch, mol="nt", release=False):
    public_run(source, release=release)
    parent = dict(source["run"], id=123456, status="completed", conclusion="success", run_attempt=4)
    align = dict(source["copies"].pop(), id=98765)
    align["name"] = align["name"][:-1] + "4"
    source["run"].update(event="workflow_dispatch", path=".github/workflows/public-molecule.yml",
                         display_title=f"Public IQ-TREE / gamma / {mol} / 123456 / 98765")
    other = 1 if mol == "nt" else 0
    del source["jobs"][other - 2], source["copies"][other], source["caches"][other]
    job = source["jobs"][-1]
    job["name"] = job["name"].split("Public trees / ")[1]
    base = retry.api

    def fake(path, method="GET"):
        if path == "runs/123456":
            return parent
        if path.startswith("runs/123456/artifacts?"):
            return dict(total_count=1, artifacts=[align])
        return base(path, method)

    monkeypatch.setattr(retry, "api", fake)
    return parent, align, job


@pytest.mark.parametrize("mol,release", [("nt", True), ("aa", False)])
@pytest.mark.parametrize("attempt", [1, 20, 21])
def test_only_independent_child_gets_retried(source, monkeypatch, mol, release, attempt):
    molecule_run(source, monkeypatch, mol=mol, release=release)
    set_attempt(source, attempt)
    result = retry.resume(123, attempt, dry_run=False)
    if attempt == 21:
        assert not source["sent"]
    else:
        assert f"{attempt}/20" in result
        assert source["sent"] == ["runs/123/rerun-failed-jobs"]


@pytest.mark.parametrize("target,changes", [
    ("parent", dict(id=7)), ("parent", dict(head_branch="dev")),
    ("parent", dict(head_repository=None)), ("parent", dict(head_repository={"full_name": "fork/repo"})),
    ("parent", dict(path=".github/workflows/candidate-trees.yml")), ("parent", dict(event="push")),
    ("parent", dict(display_title="Public IQ-TREE / beta")), ("parent", dict(run_attempt=3)),
    ("parent", dict(path=".github/workflows/prerelease-genus.yml")),
    ("alignment", dict(expired=True)), ("alignment", dict(size_in_bytes=0)),
    ("alignment", dict(id=765)), ("alignment", dict(name="candidate-align-public-gammatorquevirus_2025.2-4")),
    ("alignment", dict(name="candidate-align-public-gammatorquevirus_2026x1-4")),
    ("job", dict(name="IQ-TREE 2 proteins / aa")), ("job", dict(name="Public trees / IQ-TREE 2 nucleotides / nt")),
    ("job", dict(name="Publish")), ("job", dict(steps=[{"name": "Install tool", "conclusion": "failure"}])),
    ("run", dict(display_title="Public IQ-TREE / gamma / nt / 123456 / bad")),
    ("run", dict(display_title="Public IQ-TREE / beta / nt / 123456 / 98765")),
    ("run", dict(head_branch="dev")), ("run", dict(event="push")), ("run", dict(conclusion="cancelled")),
    ("copy", dict(expired=True)), ("copy", dict(name="candidate-paused-public-gammatorquevirus_2026.1-aa-2")),
    ("cache", dict(ref="refs/heads/dev")), ("cache", dict(size_in_bytes=0))
])
def test_child_requires_own_pause_and_matching_parent_artifact(source, monkeypatch, target, changes):
    parent, alignment, job = molecule_run(source, monkeypatch)
    targets = dict(parent=parent, alignment=alignment, job=job, run=source["run"],
                   copy=source["copies"][0], cache=source["caches"][0])
    targets[target].update(changes)
    retry.resume(123, 2, dry_run=False)
    assert not source["sent"]
