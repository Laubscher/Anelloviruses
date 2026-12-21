import copy
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess

import pytest
import yaml

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_artifacts import committed_source, REPOSITORY, WORKFLOW


class Runs:
    def __init__(self, *, created="2026-12-17T11:00:00Z", started=None, attempt=1, previous=()):
        self.current = dict(id=20, run_attempt=attempt, created_at=created,
                            run_started_at=started or created, repository={"full_name": REPOSITORY},
                            head_repository={"full_name": REPOSITORY}, head_branch="dev", event="workflow_dispatch", path=WORKFLOW)
        self.previous = list(previous)

    def get(self, path):
        if path == "/actions/runs/20":
            return self.current
        assert path == "/actions/workflows/database.yml/runs?branch=dev&per_page=100&page=1"
        return {"workflow_runs": [self.current, *self.previous]}


def prior(*, ended="2026-12-17T12:00:00Z", status="completed", conclusion="success"):
    return dict(id=10, event="workflow_dispatch", created_at="2026-12-17T10:00:00Z",
                run_started_at="2026-12-17T10:00:00Z", updated_at=ended,
                status=status, conclusion=conclusion)


@pytest.mark.parametrize("status", ["completed", "in_progress", "queued"])
@pytest.mark.parametrize("mode", ["check", "download", "representatives", "update", "global", "tree"])
def test_queued_request_runs_after_waiting_for_concurrency(status, mode, monkeypatch):
    monkeypatch.setenv("REQUEST_MODE", mode)
    api = Runs(previous=[prior(status=status)])
    result = actions.processing_guard(api, 20, 1)
    assert result == dict(ready=True, status="ready", source_run_id=20, run_attempt=1)


def test_fresh_request_after_failed_completion_is_allowed():
    api = Runs(created="2026-12-17T12:01:00Z", previous=[prior(conclusion="failure")])
    assert actions.processing_guard(api, 20, 1)["ready"]


def test_rerun_after_failure_checks_new_attempt():
    api = Runs(created="2026-12-17T11:00:00Z", started="2026-12-17T12:01:00Z",
               attempt=2, previous=[prior(conclusion="failure")])
    assert actions.processing_guard(api, 20, 2)["ready"]


def test_guard_rejects_fork_or_wrong_attempt():
    api = Runs()
    api.current["head_repository"]["full_name"] = "fork/repository"
    with pytest.raises(ValueError, match="trusted dev"):
        actions.processing_guard(api, 20, 1)
    with pytest.raises(ValueError, match="identity changed"):
        actions.processing_guard(Runs(), 20, 2)


@pytest.mark.parametrize("path", [
    "FASTA/Alphatorquevirus_2026.1.fasta", ".github/workflows/database.yml",
    "src/lookUpTable/ICTV.csv", "src/db_fake/fake/AC123.fasta", "../outside",
    "candidates/Alphatorquevirus/../evil", "candidates/Unclassified/state.json",
    "candidates/Unclassified/representatives.fasta", "candidates/Alphatorquevirus/file.py",
    "candidates/Unclassified/all_sequences.fasta", "candidates/Unclassified/tree_snapshot.json",
])
def test_commit_allowlist_refuses_unrelated_or_executable_paths(path):
    assert not actions.allowed_path(path)


@pytest.mark.parametrize("path", [
    "src/accessions.tsv", "src/accessions.json",
    "src/db_Alphatorquevirus-F/Alphatorquevirus-homin15/AC123.fasta",
    "candidates/Alphatorquevirus/state.json", "candidates/Alphatorquevirus/members.json",
    "candidates/Alphatorquevirus/all_sequences.fasta", "candidates/Alphatorquevirus/tree_snapshot.json",
    "candidates/Unclassified/review.tsv", "candidates/Unclassified/review.json",
    "candidates/Unclassified/sequences/" + "a" * 64 + ".fasta",
])
def test_commit_allowlist_accepts_only_data_contract(path):
    assert actions.allowed_path(path)


@pytest.fixture
def checkout(tmp_path):
    repo = tmp_path / "repo"
    repo.mkdir()
    actions.git(repo, "init", "-q", "--initial-branch=dev")
    (repo / "src/db_Hetorquevirus-NA/Hetorquevirus-hominid1").mkdir(parents=True)
    (repo / "src/accessions.tsv").write_text("registry baseline\n")
    (repo / "src/db_Hetorquevirus-NA/Hetorquevirus-hominid1/AC100.fasta").write_text(">AC100\nATGCAATAA\n")
    (repo / "unrelated.txt").write_text("baseline\n")
    actions.git(repo, "add", ".")
    actions.git(repo, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "baseline")
    return repo


def prepare(repo, output):
    base = actions.git(repo, "rev-parse", "HEAD").decode().strip()
    names = ["src/accessions.tsv", "src/db_Hetorquevirus-NA/Hetorquevirus-hominid1/AC101.fasta", "candidates/Hetorquevirus/state.json"]
    for name, content in zip(names, ("registry changed\n", ">AC101\nATGGATTAA\n", "{}\n")):
        path = repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
    result = actions.prepare_producer(repo, output, {"status": "ready", "changed_files": names},
                                      base_sha=base, origin_sha=base, run_id=123, run_attempt=1)
    return result


def test_commit_contains_only_manifest_and_preserves_existing_index(checkout, tmp_path):
    output = tmp_path / "artifact"
    original = prepare(checkout, output)
    (checkout / "unrelated.txt").write_text("staged user work\n")
    actions.git(checkout, "add", "unrelated.txt")
    before = (checkout / ".git/index").read_bytes()
    result = actions.finalize_candidates(checkout, output)
    assert (checkout / ".git/index").read_bytes() == before
    assert actions.git(checkout, "rev-parse", "HEAD").decode().strip() == original["base_sha"]
    changed = set(actions.git(checkout, "diff", "--name-only", original["base_sha"], result["source_sha"]).decode().splitlines())
    assert changed == {row["path"] for row in original["changes"]}
    assert actions.git(checkout, "show", result["source_sha"] + ":unrelated.txt") == b"baseline\n"
    assert not result["persisted"]


def test_payload_restores_only_on_exact_baseline(checkout, tmp_path):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    source = tmp_path / "source"
    subprocess.run(["git", "clone", "-q", str(checkout), str(source)], check=True)
    result = actions.finalize_candidates(source, output, restore=True)
    assert result["source_sha"] != info["base_sha"]
    assert (source / "candidates/Hetorquevirus/state.json").read_text() == "{}\n"


def test_modified_payload_is_rejected_before_any_restore(checkout, tmp_path):
    output = tmp_path / "artifact"
    prepare(checkout, output)
    (output / "commit-files/src/accessions.tsv").write_text("tampered\n")
    source = tmp_path / "source"
    subprocess.run(["git", "clone", "-q", str(checkout), str(source)], check=True)
    with pytest.raises(ValueError, match="payload checksum"):
        actions.finalize_candidates(source, output, restore=True)
    assert not (source / "candidates").exists()
    assert (source / "src/accessions.tsv").read_text() == "registry baseline\n"


def test_stale_checkout_refuses_commit(checkout, tmp_path):
    output = tmp_path / "artifact"
    prepare(checkout, output)
    actions.git(checkout, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "--allow-empty", "-qm", "new source")
    with pytest.raises(ValueError, match="checkout changed"):
        actions.finalize_candidates(checkout, output)


@pytest.mark.parametrize("path", ["src/.update2026-application.json", "src/.scanellome-merge.json", "candidates/.transactions/pending.json"])
def test_unfinished_journal_blocks_persistence(checkout, tmp_path, path):
    output = tmp_path / "artifact"
    prepare(checkout, output)
    target = checkout / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("{}")
    with pytest.raises(ValueError, match="journal is unfinished"):
        actions.finalize_candidates(checkout, output)


def test_staging_cannot_replace_an_existing_database_sequence(checkout, tmp_path):
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    name = "src/db_Hetorquevirus-NA/Hetorquevirus-hominid1/AC100.fasta"
    (checkout / name).write_text(">AC100\nATGGATTAA\n")
    actions.prepare_producer(checkout, tmp_path / "artifact", {"status": "ready", "changed_files": [name]},
                             base_sha=base, origin_sha=base, run_id=123, run_attempt=1)
    with pytest.raises(ValueError, match="cannot be replaced"):
        actions.finalize_candidates(checkout, tmp_path / "artifact")


def test_git_environment_does_not_carry_processing_secrets(monkeypatch):
    for name in ("GH_TOKEN", "GITHUB_TOKEN", "NCBI_API_KEY"):
        monkeypatch.setenv(name, "private")
    env = actions.git_environment()
    assert not {"GH_TOKEN", "GITHUB_TOKEN", "NCBI_API_KEY"} & env.keys()
    assert "private" not in env.values()


def test_incomplete_genus_cycle_still_commits_finalized_other_genus(checkout, tmp_path):
    output = tmp_path / "artifact"
    info = prepare(checkout, output)
    info["cycle_status"] = "incomplete"
    (output / actions.PRODUCER).write_text(json.dumps(info))
    result = actions.finalize_candidates(checkout, output)
    assert result["status"] == "committed" and result["cycle_status"] == "incomplete"
    assert actions.git(checkout, "show", result["source_sha"] + ":candidates/Hetorquevirus/state.json") == b"{}\n"


def test_shared_metadata_failure_blocks_even_ready_exports(checkout, tmp_path):
    output = tmp_path / "artifact"
    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    summary = dict(status="incomplete", metadata_error="Repository inputs changed",
                   exports=[dict(genus="Hetorquevirus", status="ready")],
                   changed_files=["src/accessions.tsv"])
    with pytest.raises(ValueError, match="metadata"):
        actions.prepare_producer(checkout, output, summary, base_sha=base, origin_sha=base,
                                 run_id=123, run_attempt=1)
    assert not (output / actions.PRODUCER).exists()
    assert not (output / "commit-files").exists()


def test_legacy_request_suffix_is_parsed_explicitly():
    path = Path(__file__).parents[1] / ".github/scripts/run_database.py"
    spec = importlib.util.spec_from_file_location("candidate_run_database", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    assert module.parse_request("review gamma rc1 at 2026-12-16T20:28:00+01:00") == ("update", ["gamma"])
    assert module.parse_request("collect alpha beta") == ("download", ["alpha", "beta"])
    with pytest.raises(ValueError):
        module.parse_request("review gamma at nonsense")


def test_writer_jobs_share_pages_lock_while_build_jobs_do_not():
    root = Path(__file__).parents[1] / ".github/workflows"
    workflow = lambda name: yaml.load((root / name).read_text(), Loader=yaml.BaseLoader)
    database, trees, releases = map(workflow, ["database.yml", "candidate-tree-jobs.yml", "prerelease-genus.yml"])
    group = releases["jobs"]["publish"]["concurrency"]["group"]
    assert database["jobs"]["persist"]["concurrency"]["group"] == group
    assert trees["jobs"]["publish"]["concurrency"]["group"] == group
    assert "concurrency" not in database["jobs"]["database"]
    assert "concurrency" not in trees["jobs"]["preview"]
    assert database["concurrency"]["cancel-in-progress"] == "false"
    assert "always()" in trees["jobs"]["publish"]["if"]
    site, annotations, iq = map(workflow, ["candidate-site.yml", "candidate-annotations.yml", "iqtree-job.yml"])
    shared = database["concurrency"]
    writers = releases["jobs"]["publish"]["concurrency"]
    assert shared["group"] != writers["group"]
    assert "concurrency" not in trees
    assert shared == site["concurrency"] == annotations["concurrency"]
    for task in (site["jobs"]["publish"], annotations["jobs"]["persist"],
                 trees["jobs"]["publish"], database["jobs"]["persist"], iq["jobs"]["publish"]):
        assert task["concurrency"] == writers
    assert iq["jobs"]["compute"]["concurrency"]["queue"] == "max"
    assert iq["jobs"]["compute"]["concurrency"]["group"] not in {shared["group"], writers["group"]}


def test_declared_commit_requires_parent_provenance_and_dev_ancestry(tmp_path):
    origin, base, source = "a" * 40, "b" * 40, "c" * 40
    producer = dict(schema=actions.SCHEMA, status="committed", persisted=True, run_id=123,
                    run_attempt=2, origin_sha=origin, base_sha=base, source_sha=source)
    (tmp_path / actions.PRODUCER).write_text(json.dumps(producer))
    run = dict(id=123, run_attempt=2, head_sha=origin)

    class API:
        def get(self, path):
            if path.startswith("/compare/"):
                earlier = path.split("/")[-1].split("...")[0]
                return {"status": "ahead", "merge_base_commit": {"sha": earlier}}
            assert path == "/commits/" + source
            return {"parents": [{"sha": base}], "commit": {"message": "\n".join([
                "Update persistent candidates", "Producer-Run: 123", "Producer-Attempt: 2", "Producer-Origin: " + origin])}}

    assert committed_source(tmp_path, run, API()) == (source, producer)

    class Diverged(API):
        def get(self, path):
            if path.endswith("...dev"):
                return {"status": "diverged", "merge_base_commit": {"sha": origin}}
            return super().get(path)

    with pytest.raises(ValueError, match="trusted producer ancestry"):
        committed_source(tmp_path, run, Diverged())


def test_accepted_record_and_public_review_sequence_survive_restore_commit_and_provenance(checkout, tmp_path):
    from scanellome_db.candidate_trees import build_previews

    base = actions.git(checkout, "rev-parse", "HEAD").decode().strip()
    sequence = b">AC102\nATGNNNTAA\n"
    key = hashlib.sha256(sequence).hexdigest()
    contents = {
        "src/db_Hetorquevirus-NA/Hetorquevirus-hominid1/AC101.fasta": b">AC101\nATGGATTAA\n",
        "src/accessions.tsv": b"accepted AC101; review AC102\n",
        "candidates/Hetorquevirus/state.json": b"{}\n",
        "candidates/Hetorquevirus/review.json": json.dumps({"AC102": {"sequence": key}}).encode(),
        "candidates/Hetorquevirus/review.tsv": b"accession\treason\nAC102\tambiguous\n",
        "candidates/Hetorquevirus/sequences/" + key + ".fasta": sequence,
    }
    for name, raw in contents.items():
        path = checkout / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    artifact = tmp_path / "artifact"
    actions.prepare_producer(checkout, artifact, {"status": "incomplete", "exports": [], "changed_files": list(contents)},
                             base_sha=base, origin_sha=base, run_id=123, run_attempt=1)
    source = tmp_path / "exact-source"
    subprocess.run(["git", "clone", "-q", str(checkout), str(source)], check=True)
    info = actions.finalize_candidates(source, artifact, restore=True)
    commit = info["source_sha"]
    for name, raw in contents.items():
        assert actions.git(source, "show", commit + ":" + name) == raw
    assert info["genera"] == ["Hetorquevirus"]
    # The local commit stands in for a successful remote push; no network write is performed.
    info["persisted"] = True
    (artifact / actions.PRODUCER).write_text(json.dumps(info))

    class CommitAPI:
        def get(self, path):
            if path.startswith("/compare/"):
                left, right = path.rsplit("/", 1)[-1].split("...")
                right = commit if right == "dev" else right
                ancestor = actions.git(source, "merge-base", left, right).decode().strip()
                return {"status": "identical" if left == right else "ahead", "merge_base_commit": {"sha": ancestor}}
            assert path == "/commits/" + commit
            return {"parents": [{"sha": base}], "commit": {"message": actions.git(source, "log", "-1", "--format=%B", commit).decode()}}

    verified, producer = committed_source(artifact, {"id": 123, "run_attempt": 1, "head_sha": base}, CommitAPI())
    assert verified == commit
    actions.git(source, "update-ref", "HEAD", commit, base)
    provenance = tmp_path / "provenance.json"
    provenance.write_text(json.dumps({"source_sha": verified, "producer": producer}))
    summary = build_previews(source, artifact, tmp_path / "previews", provenance=provenance)
    assert summary["status"] == "skipped"
    assert summary["source_revision"] == commit
    assert summary["provenance"]["producer"]["genera"] == ["Hetorquevirus"]


def test_verified_state_with_zero_tree_exports_can_still_publish_review_counts(tmp_path, monkeypatch):
    bundle = tmp_path / "bundle"
    bundle.mkdir()
    source = "a" * 40
    (bundle / "provenance.json").write_text(json.dumps({
        "source_sha": source, "producer": {"persisted": True, "genera": ["Hetorquevirus"]},
    }))
    calls = []
    monkeypatch.setattr("scanellome_db.candidate_pages.publish_candidates",
                        lambda *args, **kwargs: calls.append((args, kwargs)) or "published")
    assert actions.publish_pages(tmp_path, bundle, token="test-token") == "published"
    assert calls[0][0][1] == bundle / "trees"
    assert calls[0][1]["genera"] == ["Hetorquevirus"]
    assert calls[0][1]["dry_run"] is False
    assert calls[0][1]["allow_superseded"] is True


def test_manual_updates_use_the_workflow_queue_after_identity_check(monkeypatch):
    monkeypatch.setenv("REQUEST_MODE", "update")
    api = Runs(previous=[prior()])
    assert actions.processing_guard(api, 20, 1)["ready"]
    api.current["head_branch"] = "test"
    with pytest.raises(ValueError, match="trusted dev"):
        actions.processing_guard(api, 20, 1)
    root = Path(__file__).parents[1] / ".github/workflows"
    db = yaml.load((root / "database.yml").read_text(), Loader=yaml.BaseLoader)
    assert db["concurrency"] == {"group": "scanellome-processing", "queue": "max",
                                 "cancel-in-progress": "false"}
    assert db["jobs"]["database"]["steps"][0]["with"]["ref"] == "dev"
    assert "inputs.genera" in db["run-name"]


def test_superseded_pages_do_not_announce_a_commit(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(actions, "publish_pages", lambda *a, **kw: None)
    assert actions.main(["publish-pages", "--input", str(tmp_path)]) == 0
    assert "Pages commit" not in capsys.readouterr().out


def test_queued_parent_can_only_include_exact_legacy_request_path():
    from scanellome_db.candidate_artifacts import annotation_request_path, queued_request_path

    name = ".github/requests/beta-gamma.txt"
    assert queued_request_path(name) and not annotation_request_path(name)
    assert not any(queued_request_path(path) for path in [name + ".bak", name + "/x", "src/accessions.tsv", None])
