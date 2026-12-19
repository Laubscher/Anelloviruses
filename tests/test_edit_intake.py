import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from scanellome_db import candidate_actions as actions
from test_review_batch_intake import ID, REQUEST, commit, runner, submit
from test_review_edit import correction, with_samples
from test_review_removal import GENUS, quality_repo, submit as run_cycle


def request(bundle, acc="XY123451"):
    result = correction(bundle, acc)
    result.pop("actor")
    return dict(result, schema="scanellome-candidate-curation-request-v1", request_id=ID, genus=GENUS)


@pytest.mark.parametrize("host", [None, "Pan_troglodytes"])
def test_edit_input(submit, runner, quality_repo, host):
    _, bundle = quality_repo
    data = request(bundle, "XY123453" if host else "XY123451")
    if host:
        data["host"] = host
    submit(data)
    assert runner.pushed_request(os.environ) == ("correct_orf1", GENUS, data)


@pytest.mark.parametrize("changes", [
    {"host": None}, {"host": ""}, {"host": "../Homo_sapiens"}, {"host": "Homo_sapiens\n"},
    {"host": ["Homo_sapiens"]}, {"host": "Homo_sapiens", "species": "unexpected"},
    {"host": "Homo_sapiens", "action": "exclude"},
])
def test_invalid_host_request(submit, runner, quality_repo, changes):
    _, bundle = quality_repo
    data = request(bundle, "XY123453")
    if changes.get("action") == "exclude":
        for k in ("sequence", "sequence_sha256", "note"):
            data.pop(k)
        data["species"] = ""
    submit(data | changes)
    with pytest.raises(ValueError):
        runner.pushed_request(os.environ)


def test_edit_dispatch_disabled(runner, monkeypatch):
    monkeypatch.setenv("REQUEST_MODE", "correct_orf1")
    with pytest.raises(ValueError, match="current candidate review"):
        runner._run()


def prepare(quality_repo, tmp_path, monkeypatch, acc="XY123451", *, override=None):
    repo, bundle = quality_repo
    if acc == "XY123453":
        bundle = with_samples(repo, tmp_path / "samples")
    return prepare_artifact(repo, request(bundle, acc), tmp_path, monkeypatch, override=override)


def prepare_artifact(repo, data, tmp_path, monkeypatch, *, override=None):
    monkeypatch.chdir(repo.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data | (override or {})))
    origin = commit()
    event = tmp_path / "push.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    output = tmp_path / "artifact"
    result = run_cycle(repo, output, dict(data, actor="tester", origin=origin, run_id="123"))
    info = actions.prepare_producer(repo.root, output, result, base_sha=origin, origin_sha=origin,
                                    run_id=123, run_attempt=1)
    source = tmp_path / "pristine"
    actions.git(".", "clone", "-q", str(repo.root), str(source))
    context = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY,
                   GITHUB_EVENT_NAME="push", GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event),
                   GITHUB_REF="refs/heads/dev", GITHUB_SHA=origin, GITHUB_RUN_ID="123")
    name, = [r["path"] for r in info["changes"] if r["path"].startswith("src/db_")]
    return source, output, context, name


@pytest.mark.parametrize("acc", ["XY123451", "XY123452", "XY123453"])
def test_committed_edit_persists(quality_repo, tmp_path, monkeypatch, acc):
    source, output, env, name = prepare(quality_repo, tmp_path, monkeypatch, acc)
    source_data = (output / "commit-files" / name).read_bytes()
    result = actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert actions.git(source, "show", result["source_sha"] + ":" + name) == source_data
    assert result["status"] == "committed"


@pytest.mark.parametrize("reason", ["no_hit", "multiple_species"])
@pytest.mark.parametrize("missing_host", [False, True])
def test_assignment_correction_persists_only_rechecked_record(repo, tmp_path, monkeypatch, reason, missing_host):
    from scanellome_db.candidate_quality import CandidateQualityGate
    from scanellome_db.candidate_state import load_candidate, sha
    from test_assignment_edit import ACC, KEY, correction as assignment_correction, make_assignment

    bundle = make_assignment(repo, tmp_path / "initial", reason, missing_host=missing_host)
    original = json.loads(bundle["files"]["review.json"])["records"][KEY]
    data = dict(assignment_correction(bundle), schema="scanellome-candidate-curation-request-v1",
                request_id=ID, genus=GENUS)
    data.pop("actor")
    if missing_host:
        data["host"] = "Pan_troglodytes"
    revised = data["sequence"]
    checked = []
    evaluate = CandidateQualityGate.evaluate

    def inspect(self, acc, sequence, species):
        checked.append((acc, sequence))
        return evaluate(self, acc, sequence, species)

    monkeypatch.setattr(CandidateQualityGate, "evaluate", inspect)
    source, output, env, name = prepare_artifact(repo, data, tmp_path, monkeypatch)
    assert checked == [(ACC, revised)]
    assert name.endswith(f"/{ACC}.Pt.fasta") and not (source / name).exists()
    # The persistence job runs without the scientific dependencies.
    subprocess.run([
        sys.executable, "-BS", "-c",
        "import os,sys; from scanellome_db.candidate_actions import finalize_candidates; "
        "finalize_candidates(*sys.argv[1:], restore=True, run_context=os.environ)",
        str(source), str(output),
    ], env=dict(env, PATH=os.environ["PATH"], PYTHONPATH=str(Path(actions.__file__).parents[1])), check=True)
    result = json.loads((output / actions.PRODUCER).read_bytes())
    assert result["status"] == "committed"
    assert actions.git(source, "show", result["source_sha"] + ":" + name) == f">{ACC}\n{revised}\n".encode()
    files = load_candidate(source, GENUS)["files"]
    row = json.loads(files["review.json"])["records"][KEY]
    assert row["status"] == "superseded" and row.get("recombination") == original.get("recombination")
    assert row["resolution"].get("host") == data.get("host")
    member = json.loads(files["members.json"])[ACC]
    assert member["status"] == "eligible" and member["sequence_sha256"] == sha(revised.encode())
    assert "recombination" not in member


def test_modified_edit_request_rejected_before_restore(quality_repo, tmp_path, monkeypatch):
    source, output, env, name = prepare(quality_repo, tmp_path, monkeypatch, override={"note": "different note"})
    before = (source / name).read_bytes()
    with pytest.raises(ValueError, match="submitted review"):
        actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert (source / name).read_bytes() == before


@pytest.mark.parametrize("case,submitted", [
    ("existing", "Homo_sapiens"), ("known", "Homo_sapiens"), ("known", "Pan_troglodytes"),
    ("missing", "Unknown_host"), ("missing", "Homo_sapiens"), ("missing", "../Pan_troglodytes"),
])
def test_persistence_refuses_unauthorized_host(quality_repo, tmp_path, monkeypatch, case, submitted):
    repo, bundle = quality_repo
    override = {"host": submitted}
    if case == "missing":
        data = dict(request(bundle, "XY123453"), host="Pan_troglodytes")
        source, output, env, _ = prepare_artifact(repo, data, tmp_path, monkeypatch, override=override)
    else:
        acc = "XY123451" if case == "existing" else "XY123453"
        source, output, env, _ = prepare(quality_repo, tmp_path, monkeypatch, acc, override=override)
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert not actions.git(source, "status", "--porcelain")


def test_edit_authority_bound_to_push_and_payload(quality_repo, tmp_path, monkeypatch):
    source, output, env, name = prepare(quality_repo, tmp_path, monkeypatch)
    before = (source / name).read_bytes()
    for mismatch in [dict(GITHUB_ACTOR="other"), dict(GITHUB_EVENT_NAME="workflow_dispatch")]:
        with pytest.raises(ValueError):
            actions.finalize_candidates(source, output, restore=True, run_context=env | mismatch)
        assert (source / name).read_bytes() == before
    manifest = output / actions.PRODUCER
    info = json.loads(manifest.read_bytes())
    missing = [row for row in info["changes"] if row["path"] != name]
    data_path = output / "commit-files" / name
    original = data_path.read_bytes()
    other = name.replace("XY123451", "XY999999")
    extra = original.replace(b"XY123451", b"XY999999")
    (output / "commit-files" / other).write_bytes(extra)
    added = info["changes"] + [dict(path=other, sha256=hashlib.sha256(extra).hexdigest())]
    for invalid in (missing, added):
        manifest.write_text(json.dumps(dict(info, changes=invalid)))
        with pytest.raises(ValueError, match="submitted review"):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert (source / name).read_bytes() == before and not (source / other).exists()
    for raw in (original.replace(b"XY123451", b"XY123452"), original + b"\n", before):
        data_path.write_bytes(raw)
        row, = [r for r in info["changes"] if r["path"] == name]
        row["sha256"] = hashlib.sha256(raw).hexdigest()
        manifest.write_text(json.dumps(info))
        with pytest.raises(ValueError):
            actions.finalize_candidates(source, output, restore=True, run_context=env)
        assert (source / name).read_bytes() == before
