import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_state import load_candidate
from test_review_batch_intake import ID, REQUEST, STATE, commit, request, runner, submit
from test_review_recheck import ACC, GENUS, KEY, QUERY, accept_request, make_deferred, recheck_request
from test_review_removal import quality_repo, submit as run_cycle


@pytest.fixture(autouse=True)
def push_context(monkeypatch):
    monkeypatch.setenv("GITHUB_EVENT_NAME", "push")


def pending(action):
    data = request()
    data.pop("species")
    data.pop("review_ids")
    fields = {"review_ids": [KEY]} if action == "recheck" else {"review_id": KEY}
    return dict(data, action=action, **fields)


@pytest.mark.parametrize("action,changes", [
    ("recheck", {}), ("recheck", {"review_ids": [f"{i:064x}" for i in range(100)]}),
    ("accept_review", {}), ("accept_review", {"host": "Pan_troglodytes"}),
])
def test_review_push_and_stale_guard(submit, runner, action, changes):
    data = pending(action) | changes
    api = submit(data)
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == (action, GENUS, data)
    STATE.write_text('{"generation":5}')
    commit()
    with pytest.raises(ValueError, match="Candidate changed"):
        actions.processing_guard(api, 20, 1)


@pytest.mark.parametrize("action", ["recheck", "accept_review"])
def test_review_rejects_dispatch_and_mixed_push(submit, runner, monkeypatch, action):
    monkeypatch.setenv("REQUEST_MODE", action)
    with pytest.raises(ValueError, match="current candidate review"):
        runner._run()
    Path("extra").write_text("unrelated")
    api = submit(pending(action))
    with pytest.raises(ValueError, match="separate push"):
        actions.processing_guard(api, 20, 1)


@pytest.mark.parametrize("action,changes", [
    ("recheck", {"review_ids": []}), ("recheck", {"review_ids": [KEY, KEY]}),
    ("recheck", {"review_ids": [KEY.upper()]}), ("recheck", {"review_ids": [1]}),
    ("recheck", {"review_ids": [f"{i:064x}" for i in range(101)]}),
    ("recheck", {"host": "Homo_sapiens"}), ("recheck", {"species": ""}),
    ("recheck", {"review_id": KEY}), ("recheck", {"sequence": "AAA"}),
    ("accept_review", {"review_ids": [KEY]}), ("accept_review", {"review_id": KEY.upper()}),
    ("accept_review", {"host": "../bad"}), ("accept_review", {"species": "test"}),
    ("accept_review", {"sequence": "AAA"}), ("accept_review", {"note": "test"}),
])
def test_recheck_request_contract(submit, runner, action, changes):
    submit(pending(action) | changes)
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


@pytest.mark.parametrize("action", ["recheck", "accept_review"])
def test_review_routes_one_pinned_request(submit, runner, monkeypatch, tmp_path, action):
    data = pending(action)
    submit(data)
    calls = []

    def cycle(repo, selected, destination, **options):
        calls.append((selected, options["resolution"], options["refresh_only"], options["ci_stage"]))
        return {"status": "ready", "changed_files": [], "exports": []}

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", cycle)
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setenv("GITHUB_ACTOR", "curator")
    monkeypatch.setenv("GITHUB_RUN_ID", "20")
    monkeypatch.setenv("GITHUB_OUTPUT", str(tmp_path / "outputs"))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary.md"))
    monkeypatch.setenv("UPDATE_STAGE", "prepare")
    runner.run()
    decision = dict(data, actor="curator", origin=os.environ["GITHUB_SHA"], run_id="20")
    assert calls == [([GENUS], decision, True, None)]
    assert "persist_ready=true" in (tmp_path / "outputs").read_text()


def artifact(repo, tmp_path, monkeypatch, action, *, missing=False, override=None, queued=None):
    bundle = make_deferred(repo, tmp_path / "initial", host=not missing)
    if action == "accept_review":
        run_cycle(repo, tmp_path / "check", recheck_request(bundle))
        bundle = load_candidate(repo, GENUS)
        data = accept_request(bundle)
        if missing:
            data["host"] = "Pan_troglodytes"
    else:
        data = recheck_request(bundle)
    data.pop("actor")
    data.update(schema="scanellome-candidate-curation-request-v1", request_id=ID, genus=GENUS)
    monkeypatch.chdir(repo.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data | (override or {})))
    base = origin = commit()
    if queued:
        state = dict(bundle["state"], generation=bundle["state"]["generation"] + 1,
                     parent_state_sha256=bundle["state_sha256"], base_commit=origin)
        if queued == "related":
            review = STATE.with_name("review.json")
            ledger = json.loads(review.read_bytes())
            download, = [r for k, r in ledger["records"].items() if k != KEY and r["accession"] == ACC]
            download["headers"].append("changed")
            review.write_text(json.dumps(ledger))
            state["review_sha256"] = hashlib.sha256(review.read_bytes()).hexdigest()
        STATE.write_text(json.dumps(state))
        base = commit()
        data["expected_state_sha256"] = hashlib.sha256(STATE.read_bytes()).hexdigest()
    event = tmp_path / "push.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    output = tmp_path / "artifact"
    result = run_cycle(repo, output, dict(data, actor="tester", origin=origin, run_id="123"))
    info = actions.prepare_producer(repo.root, output, result, base_sha=base, origin_sha=origin,
                                    run_id=123, run_attempt=1)
    source = tmp_path / "pristine"
    actions.git(".", "clone", "-q", str(repo.root), str(source))
    context = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY,
                   GITHUB_EVENT_NAME="push", GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event),
                   GITHUB_REF="refs/heads/dev", GITHUB_SHA=origin, GITHUB_RUN_ID="123")
    return source, output, context, info


@pytest.mark.parametrize("action,queued", [
    ("recheck", "unrelated"), ("recheck", "related"), ("accept_review", "unrelated"),
])
def test_queued_request_checked_again_at_persistence(repo, tmp_path, monkeypatch, runner, action, queued):
    from scanellome_db.queued_recheck import current_request
    from test_review_batch_intake import Runs

    source, output, env, info = artifact(repo, tmp_path, monkeypatch, action, queued=queued)
    monkeypatch.chdir(source)
    for name, value in env.items():
        monkeypatch.setenv(name, value)
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary"))
    api = Runs(info["origin_sha"])
    raw = (source / REQUEST).read_bytes()
    request = json.loads(raw)
    digest = load_candidate(source, GENUS)["state_sha256"]
    args = (source, request, info["origin_sha"], info["base_sha"], digest)
    if action != "recheck" or queued == "related":
        with pytest.raises(actions.ArtifactError, match="Candidate changed"):
            actions.processing_guard(api, 20, 1)
        with pytest.raises(actions.ArtifactError, match="Candidate changed"):
            current_request(*args)
        with pytest.raises(actions.ArtifactError, match="Candidate changed"):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert not actions.git(source, "status", "--porcelain")
        return
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == ("recheck", GENUS, dict(request, expected_state_sha256=digest))
    assert current_request(*args) == dict(request, expected_state_sha256=digest)
    assert request == json.loads(raw) and request["expected_state_sha256"] != digest
    result = actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert result["status"] == "committed" and (source / REQUEST).read_bytes() == raw
    ledger = json.loads(load_candidate(source, GENUS)["files"]["review.json"])
    assert ledger["decisions"][-1] == dict(request, expected_state_sha256=digest,
                                           actor="tester", origin=info["origin_sha"], run_id="123")


@pytest.mark.parametrize("action,missing", [("recheck", False), ("accept_review", False), ("accept_review", True)])
def test_persist_review_with_standard_library(repo, tmp_path, monkeypatch, action, missing):
    source, output, env, info = artifact(repo, tmp_path, monkeypatch, action, missing=missing)
    before = load_candidate(source, GENUS)
    subprocess.run([
        sys.executable, "-BS", "-c",
        "import os,sys; from scanellome_db.candidate_actions import finalize_candidates; "
        "finalize_candidates(*sys.argv[1:], restore=True, run_context=os.environ)",
        str(source), str(output),
    ], env=dict(env, PATH=os.environ["PATH"], PYTHONPATH=str(Path(actions.__file__).parents[1])), check=True)
    result = json.loads((output / actions.PRODUCER).read_bytes())
    after = load_candidate(source, GENUS)
    assert result["status"] == "committed"
    assert after["state"]["generation"] == before["state"]["generation"] + 1
    assert after["state"]["parent_state_sha256"] == before["state_sha256"]
    sources = [item["path"] for item in info["changes"] if item["path"].startswith("src/db_")]
    if action == "recheck":
        assert not sources
        for name in ("members.json", "representatives.fasta", "all_sequences.fasta", "tree_snapshot.json"):
            assert before["files"][name] == after["files"][name]
    else:
        name, = sources
        assert name.endswith(f"/{ACC}.Pt.fasta")
        assert actions.git(source, "show", result["source_sha"] + ":" + name) == f">{ACC}\n{QUERY}\n".encode()


@pytest.mark.parametrize("action", ["recheck", "accept_review"])
def test_invalid_authority_before_restore(repo, tmp_path, monkeypatch, action):
    source, output, env, info = artifact(repo, tmp_path, monkeypatch, action)
    for mismatch in ({"GITHUB_ACTOR": "other"}, {"GITHUB_EVENT_NAME": "workflow_dispatch"},
                     {"GITHUB_EVENT_PATH": ""}, {"GITHUB_SHA": "0" * 40}):
        with pytest.raises(ValueError):
            actions.finalize_candidates(source, output, restore=True, run_context=env | mismatch)
        assert not actions.git(source, "status", "--porcelain")
    for name in [f"src/db_{GENUS}-A/{GENUS}-hominid1/XY999999.fasta", f"candidates/{GENUS}/samples.json"]:
        extra = dict(path=name, sha256="a" * 64)
        (output / actions.PRODUCER).write_text(json.dumps(dict(info, changes=info["changes"] + [extra])))
        with pytest.raises(ValueError, match="submitted review"):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert not actions.git(source, "status", "--porcelain")


@pytest.mark.parametrize("action,change", [("recheck", {"review_ids": ["0" * 64]}),
                                           ("accept_review", {"host": "Homo_sapiens"}),
                                           ("accept_review", {"expected_state_sha256": "0" * 64})])
def test_submitted_request_must_match_audit(repo, tmp_path, monkeypatch, action, change):
    source, output, env, _ = artifact(repo, tmp_path, monkeypatch, action, override=change)
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert not actions.git(source, "status", "--porcelain")


def test_recheck_rejects_unrelated_registry_and_generation_changes(repo, tmp_path, monkeypatch):
    source, output, env, info = artifact(repo, tmp_path, monkeypatch, "recheck")
    payload = output / "commit-files"
    state = json.loads((payload / STATE).read_bytes())
    for name, data in ((STATE.as_posix(), json.dumps(dict(state, generation=state["generation"] + 1)).encode()),
                       ("src/accessions.json", b"{}\n")):
        target = payload / name
        target.parent.mkdir(exist_ok=True, parents=True)
        before = target.read_bytes() if target.exists() else None
        target.write_bytes(data)
        rows = [r for r in info["changes"] if r["path"] != name]
        rows.append(dict(path=name, sha256=hashlib.sha256(data).hexdigest()))
        (output / actions.PRODUCER).write_text(json.dumps(dict(info, changes=rows)))
        with pytest.raises(ValueError):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert not actions.git(source, "status", "--porcelain")
        if before is not None:
            target.write_bytes(before)


def test_accept_refuses_changed_record_or_existing_path(repo, tmp_path, monkeypatch):
    source, output, env, info = artifact(repo, tmp_path, monkeypatch, "accept_review")
    row, = [r for r in info["changes"] if r["path"].startswith("src/db_")]
    current = output / "commit-files" / row["path"]
    raw = current.read_bytes() + b"\n"
    current.write_bytes(raw)
    row["sha256"] = hashlib.sha256(raw).hexdigest()
    existing, = source.glob(f"src/db_{GENUS}-A/*/*.fasta")
    for path in (row["path"], existing.relative_to(source).as_posix()):
        row["path"] = path
        (output / actions.PRODUCER).write_text(json.dumps(info))
        with pytest.raises(ValueError, match="submitted review"):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert not actions.git(source, "status", "--porcelain")


def test_correction_persists_after_normalizing_mixed_history(quality_repo, tmp_path, monkeypatch):
    from scanellome_db.candidate_state import install_candidate, snapshot_files
    from scanellome_db.registry import parse
    from scanellome_db.review_recheck import normalized_bundle
    from test_edit_intake import prepare_artifact, request as edit_request
    from test_review_edit import with_samples

    repo, _ = quality_repo
    acc = "XY123453"
    bundle = with_samples(repo, tmp_path / "samples")
    files = bundle["files"]
    review = json.loads(files["review.json"])
    for item in review["records"].values():
        if item["accession"] == acc:
            item["reasons"].append("missing_ictv_status")
            item["origins"].append("prior")
            item["registry_status_at_hold"] = "deferred"
    archived = {k: raw for k, raw in files.items() if k.startswith("sequences/")}
    updated, _ = snapshot_files(repo, GENUS, files["representatives.fasta"], json.loads(files["members.json"]),
                                review, archived, version=bundle["state"]["target_version"],
                                counts=bundle["state"]["counts"], previous=bundle)
    before = install_candidate(repo, GENUS, updated, expected_state_hash=bundle["state_sha256"])
    data = edit_request(normalized_bundle(before, parse(repo.history.read_bytes())), acc)
    source, output, env, name = prepare_artifact(repo, data, tmp_path, monkeypatch)
    result = actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert result["status"] == "committed" and name.endswith(f"/{acc}.Pt.fasta")
    ledger = json.loads(load_candidate(source, GENUS)["files"]["review.json"])
    row = ledger["records"][data["review_id"]]
    assert row["status"] == "superseded" and row["prior_holds"][0]["reasons"] == ["missing_ictv_status"]
