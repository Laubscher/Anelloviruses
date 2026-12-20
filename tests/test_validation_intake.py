import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_cycle import _build_genus
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import write_fasta
from scanellome_db.registry import migrate_bytes, refresh_json
from test_candidate_recombination import KEY as MULTIPLE, SECOND, fake_screen, process, registered
from test_edit_intake import prepare_artifact
from test_no_hit_review import KEY as NO_HIT, TARGET, no_hit_repo
from test_recheck_intake import push_context
from test_review_batch_intake import GENUS, ID, REQUEST, STATE, commit, runner, submit
from test_review_recheck import ACC, KEY, QUERY, make_deferred, recheck_request
from test_review_removal import submit as run_cycle


def request(action, bundle=None):
    digest = bundle["state_sha256"] if bundle else sha(STATE.read_bytes())
    data = dict(schema="scanellome-candidate-curation-request-v1", request_id=ID, genus=GENUS,
                expected_state_sha256=digest, action="accept_review", review_id=KEY, monitor=True)
    if action == "release":
        data.update(action="release", review_id=NO_HIT, species=TARGET)
    elif action == "review_batch":
        data.pop("review_id")
        data.pop("monitor")
        data.update(action=action, decisions=[dict(action="accept_review", review_id=KEY, monitor=True)])
    return data


@pytest.mark.parametrize("action", ["accept_review", "release", "review_batch"])
def test_monitored_submission(submit, runner, action):
    data = request(action)
    api = submit(data)
    assert actions.processing_guard(api, 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == (action, GENUS, data)


def test_mixed_batch_runs_once_and_requires_the_original_snapshot(submit, runner, monkeypatch, tmp_path):
    data = request("review_batch")
    data["decisions"].extend([dict(action="exclude", review_id="e" * 64, species=""),
                              dict(action="accept_review", review_id="a" * 64)])
    data["confirm_representatives"] = [ACC]
    api = submit(data)
    assert actions.processing_guard(api, 20, 1)["ready"]
    calls = []

    def cycle(repo, selected, destination, **options):
        calls.append((selected, options["resolution"]))
        return {"status": "ready", "changed_files": [], "exports": []}

    monkeypatch.setattr("scanellome_db.candidate_cycle.candidate_cycle", cycle)
    for key, value in dict(RUNNER_TEMP=tmp_path, GITHUB_ACTOR="curator", GITHUB_RUN_ID=20,
                           GITHUB_OUTPUT=tmp_path / "outputs", GITHUB_STEP_SUMMARY=tmp_path / "summary.md",
                           UPDATE_STAGE="prepare").items():
        monkeypatch.setenv(key, str(value))
    runner.run()
    assert calls == [([GENUS], dict(data, actor="curator", origin=os.environ["GITHUB_SHA"], run_id="20"))]
    STATE.write_text('{"generation": 5}')
    commit()
    with pytest.raises(ValueError, match="Candidate changed"):
        actions.processing_guard(api, 20, 1)


@pytest.mark.parametrize("action", ["accept_review", "release", "review_batch"])
@pytest.mark.parametrize("bad", [False, 1, "true", None])
def test_monitor_flag_is_opt_in_only(submit, runner, action, bad):
    data = request(action)
    if action == "review_batch":
        data["decisions"][0]["monitor"] = bad
    else:
        data["monitor"] = bad
    submit(data)
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


@pytest.mark.parametrize("action", ["recheck", "exclude", "withdraw", "restore", "rescreen", "review_batch"])
def test_only_individual_approvals_can_request_monitoring(submit, runner, action):
    submit(request("accept_review") | {"action": action})
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


@pytest.mark.parametrize("action", ["release", "review_batch"])
def test_approval_cannot_share_a_push(submit, runner, action):
    Path("unrelated").write_text("extra")
    submit(request(action))
    with pytest.raises(ValueError, match="separate push"):
        runner.pushed_request(os.environ)


@pytest.mark.parametrize("fields", [{"review_id": "invalid"}, {"species": ""}, {"species": ["two"]}])
def test_monitored_release_requires_a_single_assignment(submit, runner, fields):
    submit(request("release") | fields)
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


def finalize(source, output, env, expected_key, *, monitored=True):
    subprocess.run([
        sys.executable, "-BS", "-c",
        "import os,sys; from scanellome_db.candidate_actions import finalize_candidates; "
        "finalize_candidates(*sys.argv[1:], restore=True, run_context=os.environ)",
        str(source), str(output),
    ], env=dict(env, PATH=os.environ["PATH"], PYTHONPATH=str(Path(actions.__file__).parents[1])), check=True)
    ledger = json.loads(load_candidate(source, GENUS)["files"]["review.json"])
    if monitored:
        assert ledger["monitored"][ACC]["review_id"] == expected_key
    else:
        assert ACC not in ledger.get("monitored", {})
    assert ledger["records"][expected_key]["status"] == "validated"


def test_monitored_release_preserves_no_hit_authority(no_hit_repo, tmp_path, monkeypatch):
    data = request("release", load_candidate(no_hit_repo, GENUS))
    source, output, env, _ = prepare_artifact(no_hit_repo, data, tmp_path, monkeypatch)
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env | {"GITHUB_ACTOR": "other"})
    finalize(source, output, env, NO_HIT)


def test_monitored_release_keeps_selected_species_and_host(registered, tmp_path, monkeypatch):
    fake_screen(monkeypatch)
    process(registered, tmp_path, host="Pan_troglodytes")
    data = request("release", load_candidate(registered, GENUS))
    data.update(review_id=MULTIPLE, species=SECOND)
    source, output, env, name = prepare_artifact(registered, data, tmp_path, monkeypatch)
    assert name.endswith(f"/{SECOND}/{ACC}.Pt.fasta")
    finalize(source, output, env, MULTIPLE)


@pytest.mark.parametrize("case", [
    "unchanged", "version", "species", "screen", "related", "registry", "stale", "replay", "monitor", "pending",
])
def test_queued_multiple_species_release(registered, runner, tmp_path, monkeypatch, case):
    from dataclasses import replace
    from scanellome_db.queued_recheck import current_request
    from scanellome_db.registry import encode, parse
    from test_candidate_recombination import FIRST
    from test_review_batch_intake import Runs

    fake_screen(monkeypatch)
    process(registered, tmp_path, genome=True, host="Pan_troglodytes")
    bundle = load_candidate(registered, GENUS)
    data = request("release", bundle)
    data.update(review_id=MULTIPLE, species=SECOND)
    if case != "monitor":
        data.pop("monitor")
    if case == "species":
        data["species"] = GENUS + "-hominid3"
    if case == "stale":
        data["expected_state_sha256"] = "f" * 64
    monkeypatch.chdir(registered.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data))
    origin = commit()
    event = tmp_path / "push.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    monkeypatch.setenv("GITHUB_SHA", origin)
    monkeypatch.setenv("GITHUB_EVENT_PATH", str(event))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary"))

    state = dict(bundle["state"], generation=bundle["state"]["generation"] + 1,
                 parent_state_sha256=bundle["state_sha256"], base_commit=origin)
    review = json.loads(bundle["files"]["review.json"])
    if case == "version":
        state["target_version"] = "2026.2"
    elif case == "screen":
        review["records"][MULTIPLE]["recombination"]["host"] = "Homo_sapiens"
    elif case == "related":
        other, = [row for key, row in review["records"].items() if key != MULTIPLE and row["accession"] == ACC]
        other["headers"].append("changed")
    elif case == "registry":
        entries = parse(registered.history.read_bytes())
        entries[ACC] = replace(entries[ACC], source="changed")
        registered.history.write_bytes(encode(entries))
        refresh_json(registered.src)
    elif case == "replay":
        review.setdefault("decisions", []).append(data)
    elif case == "pending":
        newer_id = "b" + ID[1:]
        newer = dict(data, request_id=newer_id, species=FIRST)
        REQUEST.with_name(newer_id + ".json").write_text(json.dumps(newer))
        commit()
    path = STATE.with_name("review.json")
    path.write_text(json.dumps(review))
    state["review_sha256"] = sha(path.read_bytes())
    STATE.write_text(json.dumps(state))
    base = commit()
    digest = sha(STATE.read_bytes())
    if case != "unchanged":
        with pytest.raises(actions.ArtifactError, match="Candidate changed"):
            current_request(".", data, origin, base, digest)
        with pytest.raises(actions.ArtifactError, match="Candidate changed"):
            actions.processing_guard(Runs(origin), 20, 1)
        return
    effective = dict(data, expected_state_sha256=digest)
    # Even another matching species cannot replace the curator's committed choice.
    with pytest.raises(actions.ArtifactError, match="Candidate changed"):
        current_request(".", dict(data, species=FIRST), origin, base, digest)
    assert current_request(".", data, origin, base, digest) == effective
    assert actions.processing_guard(Runs(origin), 20, 1)["ready"]
    assert runner.pushed_request(os.environ) == ("release", GENUS, effective)
    assert json.loads(REQUEST.read_bytes()) == data and data["expected_state_sha256"] != digest
    output, source = tmp_path / "release", tmp_path / "pristine"
    decision = dict(effective, actor="tester", origin=origin, run_id="20")
    result = run_cycle(registered, output, decision)
    actions.prepare_producer(registered.root, output, result, base_sha=base, origin_sha=origin,
                             run_id=20, run_attempt=1)
    actions.git(".", "clone", "-q", str(registered.root), str(source))
    env = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_EVENT_NAME="push",
               GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event), GITHUB_REF="refs/heads/dev",
               GITHUB_SHA=origin, GITHUB_RUN_ID="20")
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env | {"GITHUB_ACTOR": "other"})
    finalize(source, output, env, MULTIPLE, monitored=False)
    assert (source / "src" / f"db_{GENUS}-B" / SECOND / f"{ACC}.Pt.fasta").is_file()
    ledger = json.loads(load_candidate(source, GENUS)["files"]["review.json"])
    assert ledger["decisions"][-1] == decision
    assert all(row["resolution"] == decision for row in ledger["records"].values() if row["accession"] == ACC)


def test_monitored_new_approval(repo, tmp_path, monkeypatch):
    bundle = make_deferred(repo, tmp_path / "start")
    run_cycle(repo, tmp_path / "checked", recheck_request(bundle))
    data = request("accept_review", load_candidate(repo, GENUS))
    source, output, env, _ = prepare_artifact(repo, data, tmp_path, monkeypatch)
    finalize(source, output, env, KEY)


@pytest.mark.parametrize("action,finish", [("accept_review", False), ("accept_review", True), ("review_batch", False)])
def test_monitor_existing_member_without_touching_the_source(repo, tmp_path, monkeypatch, action, finish):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    fasta = repo.src / f"db_{GENUS}-A" / f"{GENUS}-hominid1" / f"{ACC}.fasta"
    write_fasta(fasta, [(ACC, QUERY)])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    _build_genus(repo, GENUS, tmp_path / "initial", requested_version="2026.1", threads=1,
                 observations=[dict(accession=ACC, sequence=QUERY, kind="orf1", header=ACC,
                                    reasons=["terminal_qc:short_n_terminus"], origin="2" * 64)])
    data = request(action, load_candidate(repo, GENUS))
    if finish:
        run_cycle(repo, tmp_path / "monitor", dict(data, actor="tester", request_id="e" * 32))
        data = request(action, load_candidate(repo, GENUS))
        data.pop("monitor")
    monkeypatch.chdir(repo.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data))
    origin = commit()
    event = tmp_path / "event.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    output = tmp_path / "output"
    result = run_cycle(repo, output, dict(data, actor="tester", origin=origin, run_id="123"))
    info = actions.prepare_producer(repo.root, output, result, base_sha=origin, origin_sha=origin,
                                    run_id=123, run_attempt=1)
    assert not any(item["path"].startswith("src/db_") for item in info["changes"])
    source = tmp_path / "pristine"
    actions.git(".", "clone", "-q", str(repo.root), str(source))
    env = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_EVENT_NAME="push",
               GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event), GITHUB_REF="refs/heads/dev",
               GITHUB_SHA=origin, GITHUB_RUN_ID="123")
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env | {"GITHUB_ACTOR": "other"})
    finalize(source, output, env, KEY, monitored=not finish)
    path = fasta.relative_to(repo.root)
    assert (source / path).read_bytes() == actions.git(source, "show", f"{origin}:{path}")
