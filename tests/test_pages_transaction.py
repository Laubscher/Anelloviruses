"""Shared Pages transactions re-plan on races without replacing unrelated files."""

from pathlib import Path
import subprocess

import pytest

from scanellome_db import publication


def git(folder, *args):
    return subprocess.check_output(["git", *args], cwd=folder, stderr=subprocess.PIPE).decode().strip()


class PagesAPI:
    def request(self, path):
        assert path == "/pages"
        return {"build_type": "legacy", "source": {"branch": "gh-pages", "path": "/"}}


@pytest.fixture
def pages(tmp_path, monkeypatch):
    remote = tmp_path / "origin.git"
    git(tmp_path, "init", "--bare", str(remote))
    source = tmp_path / "source"
    git(tmp_path, "init", "-b", "gh-pages", str(source))
    git(source, "config", "user.name", "Test")
    git(source, "config", "user.email", "test@example.invalid")
    (source / "index.html").write_text("catalogue")
    (source / "phylogeny").mkdir()
    (source / "phylogeny/published.html").write_text("published tree")
    git(source, "add", ".")
    git(source, "commit", "-m", "Initial Pages")
    git(source, "remote", "add", "origin", str(remote))
    git(source, "push", "origin", "gh-pages")
    checkout = tmp_path / "publisher"
    git(tmp_path, "clone", "-b", "gh-pages", str(remote), str(checkout))
    confirmations = []
    monkeypatch.setattr(publication, "confirm_pages", lambda *args: confirmations.append(args[0]))
    return publication.Publisher(checkout), source, remote, confirmations


def test_transaction_commits_only_planned_files_and_confirms(pages):
    service, _, remote, confirmations = pages
    checked = []
    commit = service.commit_pages(
        PagesAPI(), lambda _: {"candidates/index.html": b"candidate catalogue"},
        "Update candidates", before_push=lambda checkout: checked.append(git(checkout, "rev-parse", "HEAD")),
    )
    assert git(remote, "rev-parse", "gh-pages") == commit
    assert git(remote, "show", "gh-pages:candidates/index.html") == "candidate catalogue"
    assert git(remote, "show", "gh-pages:phylogeny/published.html") == "published tree"
    assert git(remote, "show", "gh-pages:index.html") == "catalogue"
    assert checked == confirmations == [commit]
    assert len(git(service.repo, "worktree", "list", "--porcelain").split("worktree ")) == 2


def test_noop_still_rechecks_authoritative_state(pages):
    service, _, remote, confirmations = pages
    initial = git(remote, "rev-parse", "gh-pages")
    checked = []
    commit = service.commit_pages(
        PagesAPI(), lambda _: {"index.html": b"catalogue"}, "No change",
        before_push=lambda _: checked.append(True),
    )
    assert commit == initial == git(remote, "rev-parse", "gh-pages")
    assert checked == [True]
    assert confirmations == [initial]


def test_stale_authoritative_state_prevents_even_prepared_commit(pages):
    service, _, remote, confirmations = pages
    initial = git(remote, "rev-parse", "gh-pages")

    def stale(_):
        raise ValueError("Candidate state changed")

    with pytest.raises(ValueError, match="Candidate state changed"):
        service.commit_pages(PagesAPI(), lambda _: {"index.html": b"stale"}, "Stale", before_push=stale)
    assert git(remote, "rev-parse", "gh-pages") == initial
    assert not confirmations


def test_concurrent_pages_advance_replans_and_preserves_both_changes(pages):
    service, source, remote, confirmations = pages
    planned = []
    checks = []

    def planner(checkout):
        planned.append((checkout / "index.html").read_text())
        return {"candidates/index.html": b"candidate catalogue"}

    def advance(_):
        checks.append(True)
        if len(checks) == 1:
            (source / "index.html").write_text("new release catalogue")
            git(source, "add", "index.html")
            git(source, "commit", "-m", "Concurrent release")
            git(source, "push", "origin", "gh-pages")

    commit = service.commit_pages(PagesAPI(), planner, "Update candidates", before_push=advance)
    assert planned == ["catalogue", "new release catalogue"]
    assert len(checks) == 2
    assert git(remote, "show", "gh-pages:index.html") == "new release catalogue"
    assert git(remote, "show", "gh-pages:candidates/index.html") == "candidate catalogue"
    assert confirmations == [commit]


def test_push_failure_without_branch_advance_is_not_retried(pages, monkeypatch):
    service, _, remote, confirmations = pages
    initial = git(remote, "rev-parse", "gh-pages")
    native = service.git
    plans = []

    def denied(*args, **kwargs):
        if args[0] == "push":
            raise RuntimeError("Permission denied")
        return native(*args, **kwargs)

    monkeypatch.setattr(service, "git", denied)

    def planner(_):
        plans.append(True)
        return {"candidates/index.html": b"candidate catalogue"}

    with pytest.raises(RuntimeError, match="Permission denied"):
        service.commit_pages(PagesAPI(), planner, "Update candidates")
    assert plans == [True]
    assert git(remote, "rev-parse", "gh-pages") == initial
    assert not confirmations


@pytest.mark.parametrize("filename", ["../outside.html", "/outside.html", ".git/config", "folder/../outside", "a//b", "a\\b"])
def test_transaction_rejects_unsafe_planner_paths(pages, filename):
    service, _, remote, confirmations = pages
    initial = git(remote, "rev-parse", "gh-pages")
    with pytest.raises(ValueError, match="safe relative Pages path"):
        service.commit_pages(PagesAPI(), lambda _: {filename: b"bad"}, "Invalid")
    assert git(remote, "rev-parse", "gh-pages") == initial
    assert not confirmations


def test_transaction_rejects_symlink_parent(pages):
    service, source, remote, confirmations = pages
    (source / "unsafe").symlink_to("phylogeny", target_is_directory=True)
    git(source, "add", "unsafe")
    git(source, "commit", "-m", "Symlink fixture")
    git(source, "push", "origin", "gh-pages")
    initial = git(remote, "rev-parse", "gh-pages")
    with pytest.raises(ValueError, match="symlink"):
        service.commit_pages(PagesAPI(), lambda _: {"unsafe/published.html": b"bad"}, "Invalid")
    assert git(remote, "rev-parse", "gh-pages") == initial
    assert not confirmations


def test_release_wrapper_keeps_tree_failures_and_release_links(monkeypatch, tmp_path):
    from scanellome_db.visualization import publish

    (tmp_path / "index.html").write_text("original catalogue")
    service = publication.Publisher(tmp_path)
    transactions = []
    monkeypatch.setattr(publication, "update_index", lambda content, items: content + " release links")

    def plan(*args, **kwargs):
        raise ValueError("Tree validation failed")

    monkeypatch.setattr(publish, "plan", plan)

    def commit(api, planner, message):
        transactions.append((planner(tmp_path), message))

    monkeypatch.setattr(service, "commit_pages", commit)
    with pytest.raises(RuntimeError, match="Tree publication incomplete"):
        service.update_pages([{"tag": "Yodtorquevirus_2026.1"}], object(), "a" * 40)
    assert transactions == [({"index.html": b"original catalogue release links"}, "Update SCANellome Database - Yodtorquevirus_2026.1")]


@pytest.mark.parametrize("phase", ["before_render", "before_push", "after_deploy"])
def test_fasttree_publisher_detects_new_dev_revision(pages, monkeypatch, phase):
    service, source, remote, confirmations = pages
    initial = git(remote, "rev-parse", "gh-pages")
    git(source, "push", "origin", "HEAD:dev")
    monkeypatch.setenv("SCANELLOME_PUBLISHER_SHA", initial)

    def advance():
        git(source, "commit", "--allow-empty", "-m", "New candidate interface")
        git(source, "push", "origin", "HEAD:dev")

    if phase == "before_render":
        advance()
    if phase == "after_deploy":
        monkeypatch.setattr(publication, "confirm_pages", lambda *_: advance())

    def planner(_):
        assert phase != "before_render"
        if phase == "before_push":
            advance()
        return {"candidates/index.html": b"first render"}

    with pytest.raises(SystemExit) as error:
        service.commit_pages(PagesAPI(), planner, "Publish candidates")
    assert error.value.code == 75
    assert git(service.repo, "rev-parse", "origin/dev") == git(source, "rev-parse", "HEAD")
    if phase != "after_deploy":
        assert git(remote, "rev-parse", "gh-pages") == initial
        assert not confirmations
    assert len(git(service.repo, "worktree", "list", "--porcelain").split("worktree ")) == 2
