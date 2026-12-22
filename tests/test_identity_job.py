"""Exercise identity job boundaries locally. Only temporary Git objects are written."""

import importlib.util
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

from scanellome_db import identity_fill
from scanellome_db.candidate_actions import git
from scanellome_db.config import GENERA

ROOT = Path(__file__).resolve().parents[1] / ".github"
SPEC = importlib.util.spec_from_file_location("identity_job", ROOT / "scripts/run_identity_pairs.py")
job = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(job)
GENUS = GENERA["beta"]
PREFIX = "identities/" + GENUS + "/"


def test_workflow_isolates_calculation_and_dev_write():
    workflow = yaml.load((ROOT / "workflows/identity-pairs.yml").read_text(), Loader=yaml.BaseLoader)
    assert set(workflow["on"]) == {"workflow_dispatch", "push"}
    assert workflow["on"]["push"] == {"branches": ["dev"], "paths": [job.REQUEST]}
    args = workflow["on"]["workflow_dispatch"]["inputs"]
    assert args["genus"]["options"] == ["alpha", "beta", "gamma"]
    assert args["scope"]["default"] == "representatives" and args["max_pairs"]["default"] == "10000"
    assert workflow["concurrency"] == {"group": "scanellome-processing", "queue": "max",
                                       "cancel-in-progress": "false"}
    calculate, persist = (workflow["jobs"][name] for name in ("calculate", "persist"))
    assert calculate["permissions"] == {"contents": "read"}
    assert persist["permissions"]["contents"] == "write" and persist["needs"] == "calculate"
    assert calculate["steps"][0]["with"]["ref"] == "dev"
    assert any(step.get("with", {}).get("path") == "${{ runner.temp }}/identity-view/"
               for step in calculate["steps"])
    for task in (calculate, persist):
        assert "github.ref == 'refs/heads/dev'" in task["if"]
        assert all("${{" not in step.get("run", "") for step in task["steps"])
        assert all(step["with"]["persist-credentials"] == "false"
                   for step in task["steps"] if "actions/checkout@" in step.get("uses", ""))


def commit(repo):
    git(repo, "add", "-A")
    git(repo, "-c", "user.name=test", "-c", "user.email=test@example.test", "commit", "-qm", "fixture")
    return git(repo, "rev-parse", "HEAD").decode().strip()


def offline_git(monkeypatch, base):
    calls = []

    def offline(repo, *args, **kwargs):
        if args == ("rev-parse", "FETCH_HEAD"):
            return base.encode()
        if args[0] in {"push", "fetch", "remote"}:
            calls.append(args)
            if args[0] == "remote":
                return ("https://github.com/" + job.REPOSITORY + ".git").encode()
            assert kwargs == {"token": "mock"}
            if args[0] == "fetch":
                return b""
            assert args[:3] == ("push", "--porcelain", "origin")
            return b""
        return git(repo, *args, **kwargs)

    monkeypatch.setattr(job, "git", offline)
    return calls


@pytest.fixture
def example(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    repo.mkdir()
    git(repo, "init", "-q")
    request = repo / job.REQUEST
    request.parent.mkdir(parents=True)
    request.write_text(json.dumps(dict(genus="beta", group="G", request_id="20261222-150001")))
    (repo / "src").mkdir()
    (repo / "src/keep").write_text("original")
    (repo / PREFIX).mkdir(parents=True)
    (repo / PREFIX / "pairs-00002.tsv").write_text("old")
    base = commit(repo)
    event = tmp_path / "event"
    event.write_text(json.dumps({"inputs": {"genus": "beta"}}))
    env = dict(GITHUB_REPOSITORY=job.REPOSITORY, GITHUB_REF=job.BRANCH, GITHUB_SHA=base,
               GITHUB_WORKFLOW_REF=job.WORKFLOW_REF, GITHUB_EVENT_NAME="workflow_dispatch", GITHUB_EVENT_PATH=str(event), GITHUB_RUN_ID="12",
               RUNNER_TEMP=str(tmp_path), GITHUB_STEP_SUMMARY=str(tmp_path / "summary"),
               GITHUB_OUTPUT=str(tmp_path / "out"), GH_TOKEN="mock")
    calls = offline_git(monkeypatch, base)

    def fake_fill(root, genus, group, scope, max_pairs, output):
        assert root == repo and genus == GENUS and scope == "representatives"
        assert max_pairs == 10000 and not output.is_relative_to(root)
        output.mkdir()
        for name in ("index.html", "pairs.tsv", "summary.json", "index-002.html", "pairs-002.tsv"):
            (output / name).write_text(name)
        if group != "K":
            (root / PREFIX / "pairs-00002.tsv").unlink()
            for name in ("index.json", "records.tsv", "pairs-00001.tsv"):
                (root / PREFIX / name).write_text("new")
        return dict(computed=2, reused=1, remaining=3, pair_count=5, skipped=0, report_parts=2)

    monkeypatch.setattr(identity_fill, "fill", fake_fill)
    monkeypatch.setattr(job, "verify_delta", lambda *a: calls.append(("validate", *a)))
    return repo, env, calls


def test_exact_push_blob_even_after_next_queued_request(example):
    repo, env, _ = example
    env["GITHUB_EVENT_NAME"] = "push"
    Path(env["GITHUB_EVENT_PATH"]).write_text(json.dumps(dict(after=env["GITHUB_SHA"], ref=job.BRANCH)))
    (repo / job.REQUEST).write_text('{"genus":"gamma","request_id":"other"}')
    newer = commit(repo)
    assert job._request(repo, env, newer) == dict(genus=GENUS, group="G", scope="representatives", max_pairs=10000)


@pytest.mark.parametrize("bad", [dict(max_pairs=250001), dict(max_pairs=0), dict(max_pairs="1e2"),
                                 dict(max_pairs=True), dict(genus="all"), dict(genus="he"), dict(scope="all;echo"),
                                 dict(group="../foo"), dict(group="n/a"), dict(group="NA"), dict(output="src")])
def test_invalid_requests_fail_before_calculation(example, bad):
    repo, env, calls = example
    Path(env["GITHUB_EVENT_PATH"]).write_text(json.dumps({"inputs": {"genus": "beta", **bad}}))
    with pytest.raises(ValueError):
        job.calculate(repo, env)
    assert not calls and not (Path(env["RUNNER_TEMP"]) / "identity-view").exists()


def test_no_changes_no_commit(example):
    repo, env, calls = example
    Path(env["GITHUB_EVENT_PATH"]).write_text(json.dumps({"inputs": {"genus": "beta", "group": "K"}}))
    job.calculate(repo, env)
    assert "changed=false" in Path(env["GITHUB_OUTPUT"]).read_text()
    assert not calls and not (Path(env["RUNNER_TEMP"]) / "identity-delta").exists()


def test_writes_only_verified_files_with_deletions(example):
    repo, env, calls = example
    job.calculate(repo, env)
    assert "changed=true" in Path(env["GITHUB_OUTPUT"]).read_text()
    summary = Path(env["GITHUB_STEP_SUMMARY"]).read_text()
    assert "change request_id" in summary and "each named group separately" in summary
    assert "same named group" in summary and "n/a are omitted" in summary
    assert "Report parts: 2" in summary and "index-002.html" in summary
    job.persist(repo, env)
    original = env["GITHUB_SHA"]
    validations = [call for call in calls if call[0] == "validate"]
    assert len(validations) == 2
    assert validations[0][-1] == repo and validations[1][-1] == Path(env["RUNNER_TEMP"]) / "identity-delta"
    assert calls[-1][0] == "push"
    sha, target = calls[-1][-1].split(":")
    assert target == job.BRANCH and job.SHA.fullmatch(sha)
    assert git(repo, "rev-parse", sha + "^").decode().strip() == original
    assert git(repo, "rev-parse", "HEAD").decode().strip() == original
    assert git(repo, "diff", "--no-renames", "--name-only", original, sha).decode().splitlines() == [
        PREFIX + n for n in ("index.json", "pairs-00001.tsv", "pairs-00002.tsv", "records.tsv")]
    assert not git(repo, "ls-tree", sha, "--", PREFIX + "pairs-00002.tsv")


@pytest.mark.parametrize("fault", ["other_branch", "workflow", "manifest", "unrelated", "tamper", "moved_dev"])
def test_unsafe_persistence_blocked(example, monkeypatch, fault):
    repo, env, calls = example
    job.calculate(repo, env)
    payload = Path(env["RUNNER_TEMP"]) / "identity-delta"
    if fault == "other_branch":
        env["GITHUB_REF"] = "refs/heads/main"
    elif fault == "workflow":
        env["GITHUB_WORKFLOW_REF"] = job.WORKFLOW_REF.replace("identity-pairs", "database")
    elif fault == "manifest":
        env["GITHUB_RUN_ID"] = "99"
    elif fault == "tamper":
        (payload / PREFIX / "records.tsv").write_text("edited")
    elif fault == "unrelated":
        path = payload / "manifest.json"
        info = json.loads(path.read_bytes())
        info["changes"]["src/keep"] = None
        path.write_text(json.dumps(info))
    else:
        previous = job.git
        monkeypatch.setattr(job, "git", lambda r, *a, **k: b"invalid" if a == ("rev-parse", "FETCH_HEAD")
                            else previous(r, *a, **k))
    with pytest.raises(ValueError):
        job.persist(repo, env)
    assert not any(call[0] == "push" for call in calls)


@pytest.mark.parametrize("path", [job.REQUEST, "src/keep", PREFIX + "index.json", "unrelated.txt"])
def test_only_a_queued_request_may_advance_dev(example, monkeypatch, path):
    repo, env, calls = example
    (repo / path).write_text('{"genus":"gamma","request_id":"next"}')
    tip = commit(repo)
    git(repo, "switch", "--detach", env["GITHUB_SHA"])
    job.calculate(repo, env)
    previous = job.git

    def advanced(repo, *args, **kwargs):
        if args == ("rev-parse", "FETCH_HEAD"):
            return tip.encode()
        return previous(repo, *args, **kwargs)

    monkeypatch.setattr(job, "git", advanced)
    if path == job.REQUEST:
        job.persist(repo, env)
        assert calls[-1][0] == "push"
        pushed = calls[-1][-1].split(":")[0]
        assert git(repo, "rev-parse", pushed + "^").decode().strip() == tip
        assert git(repo, "show", pushed + ":" + path) == git(repo, "show", tip + ":" + path)
    else:
        with pytest.raises(ValueError, match="Dev changed"):
            job.persist(repo, env)
        assert not any(call[0] == "push" for call in calls)


def test_real_calculation_script_and_local_identity_commit(repo, tmp_path, monkeypatch):
    pytest.importorskip("parasail")
    from scanellome_db.candidate_state import empty_review, json_bytes, sha, snapshot_files

    members, rows = {}, []
    for key, group, sequence in (("AB111111", "G", "ATGCAATAA"), ("AB111112", "G", "ATGCAGTAA"),
                                 ("AB111113", "K", "ATGCAATAA"), ("AB111114", "n/a", "ATGCAGTAA")):
        members[key] = dict(status="eligible", representative=key, sequence_sha256=sha(sequence.encode()))
        rows.append(f">{key},GENUS={GENUS},GROUP={group},SPECIES=s,GENOTYPE=n/a,HOST=n/a,ICTV=False\n{sequence}\n")
    fasta = "".join(rows).encode()
    descriptor = dict(schema="scanellome-candidate-tree-snapshot-v1", fasta="candidate_sequences.fasta",
                      sha256=sha(fasta), representatives=sorted(members), published_representatives=[],
                      published_fasta_sha256="0" * 64, groups={"G": 2, "K": 1, "NA": 1})
    files, _ = snapshot_files(repo, GENUS, fasta, members, empty_review(GENUS), {}, version="2026.2",
                              tree_files={"tree_snapshot.json": json_bytes(descriptor), "all_sequences.fasta": fasta},
                              counts=dict(tree_sequences=4, eligible_sequences=4, representatives=4, open_review=0))
    folder = repo.root / "candidates" / GENUS
    folder.mkdir(parents=True)
    for name, data in files.items():
        (folder / name).write_bytes(data)
    (repo.root / ".gitignore").write_text("work/\n")
    git(repo.root, "init", "-q")
    base = commit(repo.root)
    event = tmp_path / "event.json"
    event.write_text(json.dumps(dict(inputs=dict(genus="beta", group="", scope="representatives", max_pairs="1"))))
    env = dict(GITHUB_REPOSITORY=job.REPOSITORY, GITHUB_REF=job.BRANCH, GITHUB_WORKFLOW_REF=job.WORKFLOW_REF,
               GITHUB_SHA=base, GITHUB_EVENT_NAME="workflow_dispatch", GITHUB_EVENT_PATH=str(event),
               GITHUB_RUN_ID="123", RUNNER_TEMP=str(tmp_path), GITHUB_STEP_SUMMARY=str(tmp_path / "summary"),
               GITHUB_OUTPUT=str(tmp_path / "out"))
    pythonpath = os.pathsep.join((str(ROOT.parent), os.getenv("PYTHONPATH", "")))
    subprocess.run([sys.executable, "-B", str(SPEC.origin), "calculate"], cwd=repo.root, check=True,
                   env={**os.environ, **env, "PYTHONPATH": pythonpath})
    summary = json.loads((tmp_path / "identity-view/summary.json").read_bytes())
    assert summary["computed"] == summary["expected"] == 1 and summary["remaining"] == 0
    assert summary["groups"] == {"G": 2, "K": 1}
    calls = offline_git(monkeypatch, base)
    job.persist(repo.root, dict(env, GH_TOKEN="mock"))
    assert calls[-1][0] == "push"
    source = calls[-1][-1].split(":")[0]
    assert git(repo.root, "diff", "--name-only", base, source).decode().splitlines() == [
        PREFIX + name for name in ("index.json", "pairs-00000.tsv", "records.tsv")]
