"""Exercise the split release workflow entirely offline."""

import json
from pathlib import Path
import subprocess

import pytest
import yaml

from scanellome_db import publication, public_jobs
from scanellome_db.visualization import publish, render_pages
from test_public_iq_record import pair
from test_public_tree import GENUS, VERSION, partial
from test_publication_trees import pages, catalog, install, tree_record


def test_rebuild_tagged_public_release_and_reject_stale_inputs(repo, pair, tmp_path, pages, monkeypatch):
    def git(*args):
        return subprocess.check_output(["git", "-c", "user.name=Local", "-c", "user.email=test@example.invalid",
                                        *args], cwd=repo.root).decode().strip()

    monkeypatch.delenv("GITHUB_SHA", raising=False)
    monkeypatch.delenv("GITHUB_OUTPUT", raising=False)
    git("init", "-q")
    git("add", "src", "FASTA")
    git("commit", "-qm", "Fixture")
    origin = git("rev-parse", "HEAD")
    git("tag", GENUS + "_" + VERSION)
    git("commit", "--allow-empty", "-qm", "Later dev revision")
    service = publication.Publisher(repo.root)
    item = public_jobs.release(service, "alpha")
    assert item["revision"] == origin
    existing = install(pages, [tree_record(GENUS, VERSION)])
    (pages / "index.html").write_text(catalog(existing))
    monkeypatch.setattr(publish, "render", render_pages.render)
    with public_jobs.snapshot(service, item) as source:
        unit = public_jobs.prepare(tmp_path / "plan", item, source)
        assert unit["translation"] == "public"
        out = tmp_path / "pairs"
        out.mkdir()
        target = out / unit["unit"]
        pair.rename(target)
        manifest = target / "unit.json"
        manifest.write_text(json.dumps(unit))
        monkeypatch.setattr(service, "commit_pages", lambda api, planner, msg: planner(pages))
        files = public_jobs.publish(out, item, source, service, None)
        doc = files["phylogeny/alphatorquevirus.html"].decode()
        assert 'id="iq-aa"' in doc and "treeNT" in doc
        assert 'candidates/' not in "".join(files)
        assert "phylogeny/data/alphatorquevirus/changes-aa-0.bin" in files
        (pages / "index.html").write_text(catalog(existing, {GENUS: "2027.1"}))
        with pytest.raises(ValueError, match="release changed"):
            public_jobs.publish(out, item, source, service, None)
        manifest.write_text(json.dumps(dict(unit, digest="0" * 64)))
        with pytest.raises(ValueError, match="Incorrect public release"):
            public_jobs.publish(out, item, source, service, None)


def test_public_graph_checks_artifact_and_releases_writer_before_calculation():
    path = Path(__file__).parents[1] / ".github/workflows"
    release, public = [yaml.load((path / f).read_text(), Loader=yaml.BaseLoader)
                       for f in ("prerelease-genus.yml", "public-iq.yml")]
    assert not release.get("concurrency")
    writer = yaml.load((path / "public-stage-publish.yml").read_text(), Loader=yaml.BaseLoader)
    assert release["jobs"]["publish"]["concurrency"] == writer["jobs"]["publish"]["concurrency"]
    assert release["jobs"]["public_trees"]["strategy"]["fail-fast"] == "false"
    assert public["jobs"]["align"]["uses"].endswith("/candidate-iq-stage.yml")
    assert public["jobs"]["align"]["needs"] == "prepare"
    assert public["jobs"]["launch"]["needs"] == "align"
    assert public["jobs"]["launch"]["strategy"]["matrix"]["molecule"] == ["nt", "aa"]
    for workflow in (release, public):
        for job in workflow["jobs"].values():
            for step in job.get("steps", []):
                if "run" in step:
                    assert "fasttree" not in step["run"].lower()
                    subprocess.run(["bash", "-n"], input=step["run"], text=True, check=True)


@pytest.mark.parametrize("statuses,posts", [(["queued", "built"], 0), (["errored", "built"], 0),
                                             (["old"] * 4 + ["built"], 1)])
def test_page_confirmation_waits_for_the_correct_build(monkeypatch, statuses, posts):
    monkeypatch.setattr(publication.time, "sleep", lambda _: None)
    calls = []

    class API:
        def request(self, path, method="GET", **kwargs):
            if method == "POST":
                calls.append(path)
                return None
            state = statuses.pop(0)
            return dict(commit="other" if state == "old" else "new", status=state)

    publication.confirm_pages("new", API(), {})
    assert calls == ["/pages/builds"] * posts


def test_release_promotion_separates_candidates_from_public_pages():
    root = Path(__file__).parents[1] / ".github/workflows"

    def workflow(name):
        return yaml.load((root / (name + ".yml")).read_text(), Loader=yaml.BaseLoader)

    public = workflow("prerelease-genus")
    trigger = public["on"]["push"]
    assert trigger["branches"] == ["main"]
    assert ".github/workflows/prerelease-genus.yml" not in trigger["paths"]
    guard = public["jobs"]["publish"]["if"]
    assert "github.ref == 'refs/heads/main'" in guard
    for event in ("created", "deleted", "forced"):
        assert "!github.event." + event in guard
    assert "refs/heads/main" in workflow("public-iq")["jobs"]["prepare"]["if"]
    for name in ("database", "candidate-site", "candidate-annotations"):
        assert workflow(name)["on"]["push"]["branches"] == ["dev"]
    assert workflow("candidate-trees")["on"]["workflow_run"]["branches"] == ["dev"]


@pytest.mark.parametrize("branch", ["dev", "main"])
def test_public_release_preserves_source_metadata_across_branch_change(repo, monkeypatch, branch):
    monkeypatch.delenv("GITHUB_SHA", raising=False)
    monkeypatch.delenv("GITHUB_REF", raising=False)
    service = publication.Publisher(repo.root)
    git = service.git
    git("init", "-q", "-b", "dev")
    git("config", "user.name", "Fixture")
    git("config", "user.email", "test@example.invalid")
    git("add", "FASTA")
    git("commit", "-qm", "Introduce FASTA")
    with pytest.raises(ValueError, match="require main"):
        service.require_main()
    git("checkout", "-q", "-b", "main")
    git("commit", "--allow-empty", "-qm", "Promote release metadata")
    revision = git("rev-parse", "HEAD").decode().strip()
    service.require_main()
    git("commit", "--allow-empty", "-qm", f"Published\n\nSource-{branch}: {revision}")
    git("tag", GENUS + "_" + VERSION)
    git("checkout", "-q", "--detach")
    with pytest.raises(ValueError, match="require main"):
        service.require_main()
    monkeypatch.setenv("GITHUB_REF", "refs/heads/main")
    service.require_main()
    assert public_jobs.release(service, "alpha")["revision"] == revision


def test_release_cli_only_allows_preview_on_dev(repo, monkeypatch, capsys):
    monkeypatch.setenv("GITHUB_REF", "refs/heads/dev")
    monkeypatch.setattr(publication.Publisher, "candidates", lambda *_: [])
    monkeypatch.setattr(publication.Publisher, "assets_changed", lambda *_: False)
    args = ["--repo", str(repo.root), "--before", "a" * 40, "--after", "b" * 40]
    assert publication.main([*args, "--dry-run"]) == 0
    assert publication.main([*args, "--publish"]) == 1
    assert "require main" in capsys.readouterr().err


@pytest.fixture
def historical(repo, pair, monkeypatch):
    monkeypatch.delenv("GITHUB_SHA", raising=False)
    monkeypatch.delenv("GITHUB_OUTPUT", raising=False)
    service = publication.Publisher(repo.root)
    git = service.git
    git("init", "-q", "-b", "main")
    git("config", "user.name", "Local fixture")
    git("config", "user.email", "test@example.invalid")
    rep = repo.fasta / f"{GENUS}_{VERSION}.fasta"
    old = repo.fasta / f"{GENUS}_2025.1.fasta"
    rep.rename(old)
    git("add", "src", "FASTA")
    git("commit", "-qm", "Original representatives")
    tag_commit = git("rev-parse", "HEAD").decode().strip()
    old.rename(rep)
    git("add", "FASTA")
    git("commit", "-qm", "Reviewed tree source")
    source = git("rev-parse", "HEAD").decode().strip()
    git("commit", "--allow-empty", "-qm", "Newer code")
    reviewed = dict(version="2026.1", repVersion=VERSION, revision=source)
    monkeypatch.setattr(public_jobs, "initial", lambda: {GENUS.lower(): reviewed})
    return service, tag_commit, reviewed


@pytest.mark.parametrize("tag", [GENUS + "_2025.1", GENUS])
def test_verified_old_download_keeps_tree_and_rep_versions(historical, tag, pair, pages, tmp_path):
    service, old, reviewed = historical
    service.git("tag", tag, old)
    item = public_jobs.release(service, "alpha")
    assert item["tag"] == tag and item["revision"] == reviewed["revision"]
    assert item["version"] == "2026.1" and item["rep_version"] == VERSION
    current = dict(tree_record(GENUS), **reviewed)
    index = catalog(install(pages, [current])).replace(GENUS + "_" + VERSION, tag)
    (pages / "index.html").write_text(index)
    service.commit_pages = lambda api, planner, msg: planner(pages)
    with public_jobs.snapshot(service, item) as source:
        unit = public_jobs.prepare(tmp_path / "inputs", item, source)
        pairs = tmp_path / "pairs"
        pairs.mkdir()
        target = pairs / unit["unit"]
        pair.rename(target)
        (target / "unit.json").write_text(json.dumps(unit))
        files = public_jobs.publish(pairs, item, source, service, None)
        result = publish.payload(files[f"phylogeny/{GENUS.lower()}.html"].decode())[GENUS.lower()]
        assert result["version"] == "2026.1" and result["repVersion"] == VERSION
        assert result["revision"] == reviewed["revision"] and "aa_newick" in result
        assert publish.release_tags(files["index.html"].decode()) == publish.release_tags(index)
        (pages / "index.html").write_text(index.replace(tag, GENUS + "_2027.1"))
        with pytest.raises(ValueError, match="release changed"):
            public_jobs.publish(pairs, item, source, service, None)


@pytest.mark.parametrize("case", ["mismatch", "ambiguous", "exact_conflict", "unreviewed", "wrong_snapshot"])
def test_historical_release_requires_an_unambiguous_byte_match(historical, case):
    service, old, reviewed = historical
    if case == "mismatch":
        path = service.repo / "FASTA" / f"{GENUS}_2025.1.fasta"
        path.write_bytes((path.parent / f"{GENUS}_{VERSION}.fasta").read_bytes() + b"\n")
        service.git("add", str(path))
        service.git("commit", "-qm", "Changed tagged bytes")
        # Keep the tagged directory limited to the older release.
        service.git("rm", f"FASTA/{GENUS}_{VERSION}.fasta")
        service.git("commit", "-qm", "Historical directory")
        old = service.git("rev-parse", "HEAD").decode().strip()
        service.git("checkout", "--detach", reviewed["revision"])
    elif case == "ambiguous":
        service.git("tag", GENUS, old)
    elif case == "exact_conflict":
        service.git("tag", GENUS + "_" + VERSION, old)
    elif case == "unreviewed":
        reviewed["repVersion"] = "2025.2"
    else:
        reviewed["revision"] = old
    service.git("tag", GENUS + "_2025.1", old)
    with pytest.raises(ValueError, match="historical FASTA|matching published FASTA"):
        public_jobs.release(service, "alpha")


def test_refresh_after_an_older_run_uses_main_and_never_publishes_fastas(monkeypatch):
    import sys
    from unittest.mock import Mock
    check = Mock()
    check.git.return_value = b"a" * 40
    monkeypatch.setattr(public_jobs, "Publisher", lambda repo: check)
    monkeypatch.setattr(public_jobs, "GitHub", lambda *_: None)
    monkeypatch.setattr(public_jobs, "release", lambda *_: pytest.fail("Unexpected release"))
    monkeypatch.setenv("GITHUB_SHA", "a"*40)
    monkeypatch.setenv("GH_TOKEN", "test")
    monkeypatch.setattr(sys, "argv", ["public_jobs", "refresh"])
    public_jobs.main()
    check.require_main.assert_called_once()
    check.update_pages.assert_called_once_with([], None, "a"*40, bootstrap=True, defer_trees=True)
    monkeypatch.setenv("GITHUB_SHA", "b"*40)
    with pytest.raises(ValueError, match="Wrong workflow revision"):
        public_jobs.main()
    assert check.update_pages.call_count == 1


def test_refresh_never_dispatches_public_calculations():
    path = Path(__file__).parents[1] / ".github/workflows/prerelease-genus.yml"
    flow = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
    assert flow["on"]["workflow_run"] == dict(workflows=["SCANellome - public IQ-TREE"],
                                               branches=["main"], types=["completed"])
    assert "scanellome_db/visualization/sample_info.py" in flow["on"]["push"]["paths"]
    job = flow["jobs"]["publish"]
    assert "head_repository.full_name == github.repository" in job["if"]
    assert "head_sha != github.sha" in job["if"]
    assert "conclusion == 'success'" in job["if"]
    assert next(s for s in job["steps"] if s.get("id") == "release")["if"] == "github.event_name == 'push'"
    assert next(s for s in job["steps"] if "public_jobs refresh" in s.get("run", ""))["if"] == "github.event_name == 'workflow_run'"
    assert "github.event_name == 'push'" in flow["jobs"]["public_trees"]["if"]
