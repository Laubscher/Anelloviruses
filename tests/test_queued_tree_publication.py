"""Queued builds may skip newer generations only before planning publication."""

import json

import pytest

from scanellome_db import candidate_pages as pages


A, B = "Hetorquevirus", "Sadetorquevirus"


@pytest.fixture
def queue(tmp_path, monkeypatch):
    git = pages.Publisher(tmp_path).git
    git("init", "-q", "-b", "dev")
    git("config", "user.name", "Test")
    git("config", "user.email", "test@example.org")
    git("remote", "add", "origin", str(tmp_path))
    git("commit", "-qm", "Base", "--allow-empty")
    base = git("rev-parse", "HEAD").decode().strip()
    site = tmp_path / "site"
    site.mkdir()
    (site / "index.html").write_text('<nav aria-label="Phylogenies"></nav>')
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary"))

    def commit(*names, generation=2, parent=None):
        for genus in names:
            path = tmp_path / "candidates" / genus
            path.mkdir(parents=True, exist_ok=True)
            state_file = path / "state.json"
            state = dict(schema=pages.STATE_SCHEMA, genus=genus, target_version="2026.1",
                         base_commit=base, generation=generation,
                         counts={"representatives": 0, "open_review": 0},
                         parent_state_sha256=parent or (pages.sha256(state_file.read_bytes())
                                                        if state_file.exists() else None))
            files = {"representatives.fasta": b"", "review.json": pages.encoded({"records": {}}),
                     "review.tsv": b"accession\treason\n", "members.json": b"{}"}
            for name, key in pages.STATE_FILES.items():
                (path / name).write_bytes(files[name])
                state[key] = pages.sha256(files[name])
            state_file.write_bytes(pages.encoded(state))
        git("add", "candidates")
        git("commit", "-qm", "Candidate update", "--allow-empty")
        return git("rev-parse", "HEAD").decode().strip()

    producer = commit(A, B, generation=1)
    bundle = tmp_path / "bundle"
    for genus in (A, B):
        (bundle / genus).mkdir(parents=True)
        (bundle / genus / "tree.json").write_bytes(pages.encoded({"name": genus}))

    def publish(*, late=None, **kwargs):
        def commit_pages(self, api, planner, message, *, before_push):
            files = planner(site)
            if late:
                commit(late)
            before_push(site)
            return json.loads(files["candidates/catalog.json"])["genera"]

        monkeypatch.setattr(pages.Publisher, "commit_pages", commit_pages)
        return pages.publish_candidates(tmp_path, bundle, producer, object(), dry_run=False, **kwargs)

    return commit, publish, producer


def test_unchanged_states_keep_original_provenance(queue, tmp_path):
    commit, publish, producer = queue
    commit()
    result = publish(allow_superseded=True)
    assert set(result) == {A, B}
    assert all(record["producer_commit"] == producer for record in result.values())
    assert not (tmp_path / "summary").exists()


def test_only_newer_genus_is_skipped_when_opted_in(queue, tmp_path, capsys):
    commit, publish, producer = queue
    commit(A)
    with pytest.raises(ValueError, match="state changed"):
        publish()
    result = publish(allow_superseded=True)
    assert set(result) == {B}
    assert result[B]["producer_commit"] == producer
    summary = (tmp_path / "summary").read_text()
    assert A in summary and B not in summary
    assert "::warning::" in capsys.readouterr().out


def test_all_superseded_skip_publication(queue, tmp_path):
    commit, publish, _ = queue
    commit(A, B)
    commit(A, generation=3)
    assert publish(allow_superseded=True) is None
    assert "No candidate pages published" in (tmp_path / "summary").read_text()


@pytest.mark.parametrize("generation", [1, 2])
def test_conflicting_states_are_not_ignored(queue, generation):
    commit, publish, _ = queue
    commit(A, generation=generation, parent="f" * 64)
    with pytest.raises(ValueError, match="state changed|parent state"):
        publish(allow_superseded=True)


def test_change_after_planning_aborts_push(queue):
    commit, publish, _ = queue
    commit(A)
    with pytest.raises(ValueError, match="state changed"):
        publish(late=B, allow_superseded=True)
