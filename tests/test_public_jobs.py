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
    assert release["jobs"]["publish"]["concurrency"] == public["jobs"]["publish"]["concurrency"]
    assert release["jobs"]["public_trees"]["strategy"]["fail-fast"] == "false"
    assert public["jobs"]["calculate"]["uses"].endswith("/candidate-iq-unit.yml")
    assert public["jobs"]["publish"]["needs"] == ["prepare", "calculate"]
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
