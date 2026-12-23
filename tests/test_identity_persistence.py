"""Only verified identity data can accompany an ordinary candidate update."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_artifacts import queued_request_path
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.registry import migrate_bytes, refresh_json
from test_candidate_actions import checkout
from test_candidate_annotation_actions import virtual_commit


GENUS = "Hetorquevirus"
ROOT = "identities/" + GENUS + "/"
INDEX = ROOT + "index.json"
RECORDS = ROOT + "records.tsv"
PAGE = ROOT + "pairs-00000.tsv"
REQUEST = ".github/requests/identity-pairs.json"


def test_identity_request_may_advance_dev_without_becoming_an_export(checkout):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    added = virtual_commit(checkout, base, path=REQUEST)
    changed = virtual_commit(checkout, added, path=REQUEST, raw=b'{"request_id":"second"}')
    assert queued_request_path(REQUEST) and not actions.allowed_path(REQUEST)
    actions.require_request_changes(checkout, base, added)
    actions.require_request_changes(checkout, added, changed)
    for path, mode in ((REQUEST + ".tmp", "100644"), (PAGE, "100644"), (REQUEST, "120000")):
        other = virtual_commit(checkout, base, path=path, mode=mode)
        with pytest.raises(ValueError):
            actions.require_request_changes(checkout, base, other)


def commit(repo, *names):
    actions.git(repo, "add", "--", *names)
    actions.git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.invalid",
                "commit", "-qm", "Synthetic fixture")
    return actions.git(repo, "rev-parse", "HEAD").decode().strip()


def context(tmp_path, base, mode="update", *, version="2026.2", push_after=None):
    path = tmp_path / "event.json"
    data = (dict(after=base, before=push_after) if push_after else
            dict(inputs=dict(mode=mode, genera="he", version=version)))
    path.write_text(json.dumps(data))
    return dict(GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_REF="refs/heads/dev",
                GITHUB_WORKFLOW_REF=f"{actions.REPOSITORY}/{actions.WORKFLOW}@refs/heads/dev",
                GITHUB_SHA=base, GITHUB_RUN_ID="123", GITHUB_RUN_ATTEMPT="1",
                GITHUB_EVENT_NAME="push" if push_after else "workflow_dispatch",
                GITHUB_EVENT_PATH=str(path))


def prepare(repo, output, names, env, mode="update"):
    base = env["GITHUB_SHA"]
    return actions.prepare_producer(repo, output, dict(status="ready", changed_files=names),
                                    base_sha=base, origin_sha=base, run_id=123, run_attempt=1,
                                    run_context=env, identity_mode=mode)


def test_identity_paths_are_data_only_and_ascii():
    for path in (INDEX, RECORDS, PAGE, ROOT + "pairs-99999.tsv"):
        assert actions.allowed_path(path)
        assert not actions.allowed_path(path, adding_species=True)
    for name in ("pairs-0000.tsv", "pairs-000000.tsv", "pairs-０0000.tsv", "pairs-00000.TSV",
                 "pairs-00000.tsv.py", "records.fasta", "index.json/", "../index.json",
                 "extra/records.tsv", ".hidden", "identity.sqlite3"):
        assert not actions.allowed_path(ROOT + name)
    for genus in ("Unclassified", "he", "Other", GENUS.lower(), "."):
        assert not actions.allowed_path(f"identities/{genus}/records.tsv")


@pytest.mark.parametrize("mode", [None, "accept_review", "review_batch", "release", "withdraw", "rescreen"])
def test_curation_cannot_acquire_identity_writes(checkout, tmp_path, mode):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    with pytest.raises(ValueError, match="Identity exports require"):
        prepare(checkout, tmp_path / "output", [INDEX], context(tmp_path, base, mode), mode)


@pytest.mark.parametrize("target", ["2026.1", "curation", "annotation_workflow", "missing_event"])
def test_event_is_checked_even_when_the_manifest_claims_update(checkout, tmp_path, target):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    env = context(tmp_path, base, mode="withdraw" if target == "curation" else "update",
                  version="2026.1" if target == "2026.1" else "")
    if target == "annotation_workflow":
        env["GITHUB_WORKFLOW_REF"] = env["GITHUB_WORKFLOW_REF"].replace("database", "candidate-annotations")
    if target == "missing_event":
        del env["GITHUB_EVENT_PATH"]
    with pytest.raises(ValueError, match="Identity exports require"):
        prepare(checkout, tmp_path / "output", [INDEX], env)


@pytest.mark.parametrize("command", ["update", "review", "representatives", "curation"])
def test_legacy_request_must_be_the_committed_action(checkout, tmp_path, monkeypatch, command):
    from scanellome_db import identity_store

    before = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    legacy = checkout / ".github/requests/beta-gamma.txt"
    legacy.parent.mkdir(parents=True)
    legacy.write_text(("update" if command == "curation" else command) + " he\n")
    if command == "curation":
        path = legacy.parent / "curation" / GENUS / "record.json"
        path.parent.mkdir(parents=True)
        path.write_text("{}")
    base = commit(checkout, ".github/requests")
    env = context(tmp_path, base, push_after=before)
    (checkout / ROOT).mkdir(parents=True)
    (checkout / INDEX).write_text("{}")
    # Isolate the Git event check from the export-format validator.
    monkeypatch.setattr(identity_store, "verify_delta", lambda *args: None)
    mode = "representatives" if command == "representatives" else "update"
    if command == "curation":
        with pytest.raises(ValueError, match="Identity exports require"):
            prepare(checkout, tmp_path / "output", [INDEX], env, mode)
    else:
        assert prepare(checkout, tmp_path / "output", [INDEX], env, mode)["identity_mode"] == mode


def test_page_rotation_is_verified_twice_and_preserves_baseline(checkout, tmp_path, monkeypatch):
    from scanellome_db import identity_store

    (checkout / ROOT).mkdir(parents=True)
    for name in (INDEX, RECORDS, PAGE):
        (checkout / name).write_text("baseline")
    base = commit(checkout, "identities")
    source, out = tmp_path / "source", tmp_path / "artifact"
    actions.git(tmp_path, "clone", "-q", "--local", str(checkout), str(source))
    env = context(tmp_path, base)
    checked = []

    def verify(repo, revision, names, payload):
        assert revision == base and names == [INDEX, PAGE]
        assert (payload / INDEX).read_text() == "new"
        assert not (payload / PAGE).exists()
        checked.append((repo, payload))

    monkeypatch.setattr(identity_store, "verify_delta", verify)
    (checkout / INDEX).write_text("new")
    (checkout / PAGE).unlink()
    info = prepare(checkout, out, [INDEX, PAGE], env)
    assert info["changes"][-1] == dict(path=PAGE, sha256=None)
    assert not (out / "commit-files" / PAGE).exists()
    env["GITHUB_RUN_ATTEMPT"] = "2"
    result = actions.finalize_candidates(source, out, restore=True, run_context=env)
    assert checked == [(checkout, checkout), (source, out / "commit-files")]
    sha = result["source_sha"]
    assert actions.git(source, "show", sha + ":" + INDEX) == b"new"
    assert actions.git(source, "show", sha + ":" + RECORDS) == b"baseline"
    assert not actions.git(source, "ls-tree", sha, "--", PAGE)
    assert actions.git(source, "diff", "--name-only", base, sha, "--", "src", "FASTA", "candidates") == b""


@pytest.mark.parametrize("fault", ["hidden_file", "symlink", "null_hash", "missing_file",
                                   "missing_hash", "forged_mode", "different_request"])
def test_invalid_artifact_rejected_before_restore(checkout, tmp_path, monkeypatch, fault):
    from scanellome_db import identity_store

    source, out = tmp_path / "source", tmp_path / "artifact"
    actions.git(tmp_path, "clone", "-q", "--local", str(checkout), str(source))
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    env = context(tmp_path, base)
    (checkout / ROOT).mkdir(parents=True)
    (checkout / PAGE).write_text("new")
    monkeypatch.setattr(identity_store, "verify_delta", lambda *args: None)
    info = prepare(checkout, out, [PAGE], env)
    page = out / "commit-files" / PAGE
    if fault == "hidden_file":
        (page.parent / "extra").write_text("other")
    elif fault == "symlink":
        page.unlink()
        page.symlink_to(checkout / PAGE)
    elif fault == "null_hash":
        info["changes"][0]["sha256"] = None
    elif fault == "missing_hash":
        del info["changes"][0]["sha256"]
    elif fault == "missing_file":
        page.unlink()
    elif fault == "forged_mode":
        info["identity_mode"] = "representatives"
    else:
        env = context(tmp_path, base, mode="withdraw")
    actions.write_json(out / actions.PRODUCER, info)
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, out, restore=True, run_context=env)
    assert not (source / "identities").exists()


@pytest.mark.parametrize("name", [INDEX, RECORDS])
def test_index_and_records_cannot_be_deleted(checkout, tmp_path, name):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    with pytest.raises(ValueError, match="Only obsolete"):
        prepare(checkout, tmp_path / "output", [name], context(tmp_path, base))


@pytest.mark.parametrize("fault", ["symlink", "directory_symlink", "executable", "no_event"])
def test_reject_unsafe_identity_source_before_packing(checkout, tmp_path, fault):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    (checkout / "identities").mkdir()
    if fault == "directory_symlink":
        (checkout / ROOT).symlink_to(tmp_path, target_is_directory=True)
    else:
        (checkout / ROOT).mkdir()
    if fault == "symlink":
        (checkout / PAGE).symlink_to(checkout / "src/accessions.tsv")
    elif fault == "executable":
        (checkout / PAGE).write_text("data")
        (checkout / PAGE).chmod(0o755)
    with pytest.raises(ValueError, match="identity|Identity"):
        actions.check_delta(checkout, base, [PAGE], checkout, identity_mode="update", push=fault == "no_event")


@pytest.mark.parametrize("with_pairs", [False, True])
def test_real_export_without_candidate_changes_or_writer_dependencies(repo, tmp_path, with_pairs):
    if not all(shutil.which(tool) for tool in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT unavailable")
    if with_pairs:
        from scanellome_db.core import read_fasta, write_fasta
        from test_candidate_links_2026_2 import sequence

        published = repo.fasta / f"{GENUS}_2025.3.fasta"
        header, _ = read_fasta(published)[0]
        first = header.split(",")[0]
        write_fasta(published, [(header, sequence(162)), (header.replace(first, "XY123451"), sequence(36))])
        folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
        for key, n in ((first, 162), ("XY123451", 36), ("XY123452", 0)):
            write_fasta(folder / (key + ".fasta"), [(key, sequence(n))])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    summary = candidate_cycle(repo, [GENUS], tmp_path / "refresh", version="2026.2", refresh_only=True)
    assert summary["status"] == "ready", summary
    names = sorted(name for name in summary["changed_files"] if name.startswith("identities/"))
    assert names == ([INDEX, PAGE, RECORDS] if with_pairs else [INDEX, RECORDS])
    actions.git(repo.root, "init", "-q", "-b", "dev")
    base = commit(repo.root, "src", "config", "FASTA", "candidates")
    env = context(tmp_path, base, mode="representatives")
    source, out = tmp_path / "source", tmp_path / "artifact"
    actions.git(tmp_path, "clone", "-q", "--local", str(repo.root), str(source))
    info = prepare(repo.root, out, names, env, "representatives")
    assert info["genera"] == [GENUS]

    # Recomputing the outer digest must not bypass the index and content checks.
    changed = PAGE if with_pairs else RECORDS
    path = out / "commit-files" / changed
    original = path.read_bytes()
    path.write_bytes(original + b"unexpected\n")
    row = next(r for r in info["changes"] if r["path"] == changed)
    row["sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    actions.write_json(out / actions.PRODUCER, info)
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, out, restore=True, run_context=env)
    assert not (source / "identities").exists()
    path.write_bytes(original)
    row["sha256"] = hashlib.sha256(original).hexdigest()
    actions.write_json(out / actions.PRODUCER, info)
    # The trusted persistence job runs python3 directly, outside the processing venv.
    isolated = actions.git_environment()
    isolated.pop("PYTHONPATH", None)
    subprocess.run([sys.executable, "-B", "-S", "-c",
                    "import os, sys\nfrom scanellome_db.candidate_actions import finalize_candidates\n"
                    "finalize_candidates(sys.argv[1], sys.argv[2], restore=True, run_context=os.environ)",
                    str(source), str(out)], cwd=Path(__file__).resolve().parents[1], env=isolated | env, check=True)
    sha = json.loads((out / actions.PRODUCER).read_bytes())["source_sha"]
    assert actions.git(source, "diff", "--name-only", base, sha).decode().splitlines() == names
    for name in names:
        assert actions.git(source, "show", sha + ":" + name) == (repo.root / name).read_bytes()
