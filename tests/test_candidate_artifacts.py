import copy
from contextlib import nullcontext
from email.message import Message
import hashlib
import io
import json
from pathlib import Path
import stat
from urllib.error import HTTPError
import zipfile

import pytest

from scanellome_db import candidate_artifacts as artifacts


SOURCE = "a" * 40
CONSUMER = "b" * 40


def archive_bytes(entries):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, value in entries:
            archive.writestr(name, value)
    return buffer.getvalue()


def export_archive():
    manifest = dict(schema="scanellome-representatives-v1", genus="Yodtorquevirus",
                    version="2026.1.rc1", summary=dict(final_representatives=1))
    return archive_bytes([
        ("representatives/Yodtorquevirus/run.json", json.dumps(manifest)),
        ("representatives/Yodtorquevirus/Yodtorquevirus_2026.1.rc1.fasta", ">AC12345\nATGAAATAA\n"),
    ])


class API:
    def __init__(self, data=None):
        self.data = export_archive() if data is None else data
        self.run = dict(id=123, repository=dict(full_name=artifacts.REPOSITORY),
                        head_repository=dict(full_name=artifacts.REPOSITORY),
                        path=artifacts.WORKFLOW, head_branch="dev", head_sha=SOURCE,
                        event="workflow_dispatch", status="completed", conclusion="success",
                        run_attempt=1, run_started_at="2026-01-01T12:00:00Z")
        self.artifacts = [dict(id=456, name="scanellome-database-123", expired=False,
                               expires_at="2100-01-01T00:00:00Z",
                               created_at="2026-01-01T12:01:00Z",
                               digest="sha256:" + hashlib.sha256(self.data).hexdigest(),
                               size_in_bytes=len(self.data),
                               workflow_run=dict(id=123, head_sha=SOURCE, head_branch="dev"))]
        self.calls = []

    def get(self, path):
        self.calls.append(path)
        if path == "/actions/runs/123":
            return self.run
        assert path == "/actions/runs/123/artifacts?per_page=100&page=1"
        return {"artifacts": self.artifacts}

    def download(self, identity, path):
        assert identity == 456
        self.calls.append("download:456")
        path.write_bytes(self.data)


def prepare(tmp_path, api):
    return artifacts.prepare(123, tmp_path / "input", tmp_path / "provenance.json",
                             consumer_sha=CONSUMER, api=api)


def test_exact_run_artifact_is_extracted_with_provenance(tmp_path):
    api = API()
    result = prepare(tmp_path, api)
    assert result["ready"]
    assert result["source_sha"] == SOURCE
    assert result["consumer_sha"] == CONSUMER
    assert result["source_run_attempt"] == 1
    assert result["artifact_id"] == 456
    assert result["artifact_sha256"] == hashlib.sha256(api.data).hexdigest()
    assert result["exports"] == ["representatives/Yodtorquevirus/run.json"]
    assert (tmp_path / "input/representatives/Yodtorquevirus/Yodtorquevirus_2026.1.rc1.fasta").is_file()
    assert json.loads((tmp_path / "provenance.json").read_text()) == result
    assert api.calls == ["/actions/runs/123", "/actions/runs/123/artifacts?per_page=100&page=1", "download:456", "/actions/runs/123"]


@pytest.mark.parametrize("change", [
    {"id": 124}, {"repository": {"full_name": "other/repo"}},
    {"head_repository": {"full_name": "fork/Anelloviruses"}},
    {"path": ".github/workflows/tests.yml"}, {"head_branch": "feature/test"},
    {"event": "pull_request"}, {"status": "in_progress"}, {"conclusion": "failure"},
    {"head_sha": "dev"}, {"run_attempt": 0},
])
def test_wrong_producer_is_rejected_before_download(tmp_path, change):
    api = API()
    api.run.update(change)
    with pytest.raises(ValueError):
        prepare(tmp_path, api)
    assert api.calls == ["/actions/runs/123"]
    assert not (tmp_path / "input").exists()


@pytest.mark.parametrize("change", [
    {"expired": True}, {"expires_at": "2000-01-01T00:00:00Z"},
    {"size_in_bytes": artifacts.MAX_ARCHIVE + 1}, {"digest": None},
    {"workflow_run": {"id": 999, "head_sha": SOURCE, "head_branch": "dev"}},
    {"created_at": "2025-12-01T00:00:00Z"},
])
def test_unusable_or_wrong_attempt_artifact_is_rejected(tmp_path, change):
    api = API()
    api.artifacts[0].update(change)
    with pytest.raises(ValueError):
        prepare(tmp_path, api)
    assert "download:456" not in api.calls


def test_duplicate_named_artifact_is_not_selected_arbitrarily(tmp_path):
    api = API()
    api.artifacts.append(copy.deepcopy(api.artifacts[0]))
    with pytest.raises(ValueError, match="Multiple matching"):
        prepare(tmp_path, api)


def test_missing_artifact_is_a_clean_skip(tmp_path):
    api = API()
    api.artifacts = []
    result = prepare(tmp_path, api)
    assert not result["ready"]
    assert "no database artifact" in result["skip_reason"]
    assert not (tmp_path / "input").exists()


def test_review_only_artifact_is_a_clean_skip(tmp_path):
    api = API(archive_bytes([("review/run.json", json.dumps({"schema": "scanellome-review-v1", "status": "prepared"}))]))
    result = prepare(tmp_path, api)
    assert not result["ready"]
    assert "no completed representative exports" in result["skip_reason"]


def test_checksum_failure_leaves_no_extracted_input(tmp_path):
    api = API()
    api.artifacts[0]["digest"] = "sha256:" + "0" * 64
    with pytest.raises(ValueError, match="SHA256 mismatch"):
        prepare(tmp_path, api)
    assert not (tmp_path / "input").exists()
    assert not (tmp_path / "provenance.json").exists()


@pytest.mark.parametrize("names", [
    ["../outside"], ["/absolute"], ["C:/outside"], ["folder\\file"], ["a/./file"],
    ["a//file"], ["file", "file"], ["File", "file"], ["a", "a/file"],
    ["a/file", "a"], ["a. /file"], ["CON.txt"],
])
def test_unsafe_archive_paths_and_collisions_are_rejected(tmp_path, names):
    with pytest.warns(UserWarning) if names == ["file", "file"] else nullcontext():
        data = archive_bytes([(name, "data") for name in names])
    with pytest.raises(ValueError):
        prepare(tmp_path, API(data))
    assert not (tmp_path / "input").exists()
    assert not (tmp_path / "outside").exists()


def test_archive_symlink_is_rejected(tmp_path):
    link = zipfile.ZipInfo("link")
    link.create_system = 3
    link.external_attr = (stat.S_IFLNK | 0o777) << 16
    with pytest.raises(ValueError, match="symlink"):
        prepare(tmp_path, API(archive_bytes([(link, "../outside")])))


def test_expanded_size_limit_is_enforced_before_extraction(tmp_path, monkeypatch):
    monkeypatch.setattr(artifacts, "MAX_EXPANDED", 5)
    with pytest.raises(ValueError, match="Expanded archive"):
        prepare(tmp_path, API(archive_bytes([("file", "123456")])))


def test_event_attempt_cannot_use_a_later_rerun(tmp_path):
    api = API()
    api.run["run_attempt"] = 2
    with pytest.raises(ValueError, match="different run attempt"):
        artifacts.prepare(123, tmp_path / "input", tmp_path / "provenance.json",
                          consumer_sha=CONSUMER, api=api, expected_attempt=1)


def test_rerun_starting_during_download_is_rejected(tmp_path):
    class Rerun(API):
        def get(self, path):
            result = copy.deepcopy(super().get(path))
            if path == "/actions/runs/123" and self.calls.count(path) > 1:
                result["run_attempt"] = 2
            return result

    with pytest.raises(ValueError, match="different run attempt"):
        prepare(tmp_path, Rerun())
    assert not (tmp_path / "input").exists()


def test_manifest_without_exported_fasta_is_not_a_ready_candidate(tmp_path):
    manifest = dict(schema="scanellome-representatives-v1", genus="Yodtorquevirus",
                    version="2026.1.rc1", summary=dict(final_representatives=1))
    with pytest.raises(ValueError, match="Missing representative export FASTA"):
        prepare(tmp_path, API(archive_bytes([("run.json", json.dumps(manifest))])))
    assert not (tmp_path / "input").exists()


@pytest.mark.parametrize("change", ["valid", "missing", "changed", "traversal"])
def test_candidate_sequence_snapshot_is_verified_before_use(tmp_path, change):
    fasta = b">AC12345\nATGAAATAA\n"
    snapshot = dict(schema="scanellome-candidate-tree-snapshot-v1",
                    fasta="candidate_sequences.fasta", sha256=hashlib.sha256(fasta).hexdigest())
    if change == "traversal":
        snapshot["fasta"] = "../candidate_sequences.fasta"
    manifest = dict(schema="scanellome-representatives-v1", genus="Yodtorquevirus",
                    version="2026.1.rc1", summary=dict(final_representatives=1), candidate_tree=snapshot)
    entries = [("run.json", json.dumps(manifest)), ("Yodtorquevirus_2026.1.rc1.fasta", fasta)]
    if change != "missing":
        entries.append(("candidate_sequences.fasta", fasta if change != "changed" else fasta + b"\n"))
    if change == "valid":
        assert prepare(tmp_path, API(archive_bytes(entries)))["ready"]
    else:
        with pytest.raises(ValueError, match="[Cc]andidate"):
            prepare(tmp_path, API(archive_bytes(entries)))
        assert not (tmp_path / "input").exists()


def test_existing_output_and_symlink_parents_are_preserved(tmp_path):
    (tmp_path / "input").mkdir()
    (tmp_path / "input/keep").write_text("keep")
    with pytest.raises(ValueError, match="already exists"):
        prepare(tmp_path, API())
    assert (tmp_path / "input/keep").read_text() == "keep"
    target = tmp_path / "target"
    target.mkdir()
    (tmp_path / "link").symlink_to(target, target_is_directory=True)
    with pytest.raises(ValueError, match="parent is a symlink"):
        artifacts.prepare(123, tmp_path / "link/input", tmp_path / "p.json", consumer_sha=CONSUMER, api=API())


def test_redirect_download_never_forwards_github_token(tmp_path):
    class Redirect:
        def open(self, request, timeout):
            assert request.headers["Authorization"] == "Bearer secret"
            headers = Message()
            headers["Location"] = "https://storage.example/artifact.zip?signature=private"
            raise HTTPError(request.full_url, 302, "Found", headers, None)

    class Storage:
        def open(self, request, timeout):
            assert "Authorization" not in request.headers
            assert "secret" not in request.full_url
            return io.BytesIO(b"archive")

    api = artifacts.GitHub("secret")
    api.api, api.downloads = Redirect(), Storage()
    api.download(456, tmp_path / "download.zip")
    assert (tmp_path / "download.zip").read_bytes() == b"archive"


def test_workflow_uses_read_only_exact_run_and_separate_checkouts():
    import yaml
    path = Path(__file__).parents[1] / ".github/workflows/candidate-trees.yml"
    router = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
    assert router["permissions"] == {}
    assert router["on"]["workflow_run"]["workflows"] == ["SCANellome - database", "SCANellome - candidate annotations"]
    assert router["on"]["workflow_run"]["types"] == ["completed"]
    workflow = yaml.load(path.with_name("candidate-tree-jobs.yml").read_text(), Loader=yaml.BaseLoader)
    assert workflow["permissions"] == {"contents": "read", "actions": "read"}
    steps = workflow["jobs"]["prepare"]["steps"]
    preview = workflow["jobs"]["preview"]["steps"]
    for stage, source in [
        (steps, "${{ steps.input.outputs.source_sha || steps.current.outputs.source_sha }}"),
        (preview, "${{ needs.prepare.outputs.source_sha }}"),
    ]:
        checkouts = [step for step in stage if step.get("uses", "").startswith("actions/checkout@")]
        assert [step["with"]["path"] for step in checkouts] == ["consumer", "source"]
        assert all(step["with"]["persist-credentials"] == "false" for step in checkouts)
        assert checkouts[0]["with"]["ref"] == "${{ github.sha }}"
        assert checkouts[1]["with"]["ref"] == source
    token_steps = [step for step in steps if "GH_TOKEN" in step.get("env", {})]
    assert len(token_steps) == 1 and token_steps[0]["id"] == "input"
    fetch = token_steps[0]
    assert fetch["env"]["SOURCE_RUN_ID"] == "${{ inputs.run_id }}"
    assert fetch["env"]["SOURCE_RUN_ATTEMPT"] == "${{ inputs.source_attempt || '0' }}"
    assert '--run-id "$SOURCE_RUN_ID" --run-attempt "$SOURCE_RUN_ATTEMPT"' in fetch["run"]
    build = next(step for step in preview if step["name"] == "Build candidate tree previews")
    assert build["working-directory"] == "consumer"
    assert "env" not in build
    assert "-m scanellome_db.dual_jobs collect" in build["run"]
    assert '--repo "$GITHUB_WORKSPACE/source"' in build["run"]
    assert '--results "$RUNNER_TEMP/pairs"' in build["run"]


@pytest.mark.parametrize("failure", ["api", "checksum", "expired"])
def test_download_failure_saves_safe_diagnostic(tmp_path, monkeypatch, capsys, failure):
    api = API()
    if failure == "api":
        def unavailable(_path):
            raise HTTPError("https://storage.example/?signature=PRIVATE", 403,
                            "token=SECRET", Message(), None)
        api.get = unavailable
    elif failure == "checksum":
        api.artifacts[0]["digest"] = "sha256:" + "0" * 64
    else:
        api.artifacts[0]["expired"] = True
    monkeypatch.setattr(artifacts, "GitHub", lambda _token: api)
    provenance = tmp_path / "results/provenance.json"
    code = artifacts.main(["--run-id", "123", "--consumer-sha", CONSUMER,
                           "--out", str(tmp_path / "input"), "--provenance", str(provenance)])
    assert code == 1
    report = json.loads(provenance.read_text())
    assert report["schema"] == "scanellome-candidate-artifact-error-v1"
    assert report["status"] == "failed"
    assert report["source_run_id"] == 123
    captured = capsys.readouterr()
    combined = provenance.read_text() + captured.out + captured.err
    assert "SECRET" not in combined and "PRIVATE" not in combined and "storage.example" not in combined
    if failure == "api":
        assert "HTTP 403" in report["error"]
    elif failure == "checksum":
        assert "SHA256 mismatch" in report["error"]
    else:
        assert "expired" in report["error"]


def test_failure_diagnostic_never_overwrites_existing_provenance(tmp_path, monkeypatch):
    provenance = tmp_path / "provenance.json"
    provenance.write_text("preserve")
    monkeypatch.setattr(artifacts, "GitHub", lambda _token: pytest.fail("Must validate paths first"))
    assert artifacts.main(["--run-id", "123", "--consumer-sha", CONSUMER,
                           "--out", str(tmp_path / "input"), "--provenance", str(provenance)]) == 1
    assert provenance.read_text() == "preserve"
