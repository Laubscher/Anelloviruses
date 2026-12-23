"""Candidate generations are counted within a target release."""

import json

import pytest

from scanellome_db import candidate_pages as site
from test_candidate_pages import (
    COMMIT, GENUS, apply_plan, make_plan, pages, snapshot_bundle, snapshot_tree, state_bundle, tree_record,
)


def release(bundle, version):
    bundle["state"]["target_version"] = version
    bundle["files"]["state.json"] = site.encoded(bundle["state"])
    bundle["state_sha256"] = site.sha256(bundle["files"]["state.json"])
    return bundle


def entry(files):
    return json.loads(files["candidates/catalog.json"])["genera"][GENUS]


@pytest.mark.parametrize("generation,parent", [(0, None), (0, "c" * 64), (1, None), (1, "f" * 64), (2, "d" * 64)])
def test_valid_initial_and_updated_snapshots(generation, parent):
    assert site.validate_state(GENUS, snapshot_bundle(generation=generation, parent=parent))


@pytest.mark.parametrize("generation,parent", [
    (-1, None), (False, None), (0.0, None), (0, "bad"), (1, 123), (2, None), (3, ""),
])
def test_invalid_generation_or_parent_rejected(generation, parent):
    with pytest.raises(ValueError, match="generation|parent"):
        site.validate_state(GENUS, snapshot_bundle(generation=generation, parent=parent))


def test_initial_tree_is_generation_zero_and_can_be_used_for_its_first_update(pages):
    initial = snapshot_bundle(generation=0)
    groups = {group: snapshot_tree(initial, group) for group in ("A", "B")}
    files = make_plan(pages, initial, {"groups": groups})
    assert entry(files)["generation"] == entry(files)["tree_generation"] == 0
    assert b"Current candidate generation 0. Tree built from generation 0." in files["candidates/alphatorquevirus-a.html"]
    apply_plan(pages, files)
    update = snapshot_bundle(generation=1, parent=initial["state_sha256"])
    current = make_plan(pages, update)
    assert entry(current)["generation"] == 1 and entry(current)["tree_generation"] == 0
    assert b"Current candidate generation 1. Tree built from generation 0." in current["candidates/alphatorquevirus-b.html"]


def test_initial_conflicts_and_first_update_still_require_exact_lineage(pages):
    initial = state_bundle(generation=0)
    apply_plan(pages, make_plan(pages, initial))
    with pytest.raises(ValueError, match="older or conflicting"):
        make_plan(pages, state_bundle(generation=0, review=1))
    for parent in (None, "a" * 64):
        with pytest.raises(ValueError, match="parent state differs"):
            make_plan(pages, state_bundle(generation=1, parent=parent))
    update = state_bundle(generation=1, parent=initial["state_sha256"])
    apply_plan(pages, make_plan(pages, update))
    with pytest.raises(ValueError, match="older or conflicting"):
        make_plan(pages, initial)


@pytest.mark.parametrize("generation,parent", [(0, None), (0, "e" * 64), (1, "f" * 64)])
def test_release_rollover_after_skipped_publications_cannot_reuse_or_restore_older_trees(pages, generation, parent):
    previous = snapshot_bundle(generation=25, parent="a" * 64)
    supplied = {"groups": {"A": snapshot_tree(previous, "A")}}
    apply_plan(pages, make_plan(pages, previous, supplied))
    current = release(snapshot_bundle(generation=generation, parent=parent), "2026.2")
    files = make_plan(pages, current)
    assert entry(files)["generation"] == generation and entry(files)["target_version"] == "2026.2"
    assert entry(files)["tree_status"] == "unavailable" and entry(files)["tree_generation"] is None
    assert b'id="payload"' not in files["candidates/alphatorquevirus-a.html"]
    with pytest.raises(ValueError, match="version differs"):
        make_plan(pages, current, supplied)
    with pytest.raises(ValueError, match="version differs"):
        make_plan(pages, current, {"group_review": {"version": "2026.1"}})
    with pytest.raises(ValueError, match="changed after"):
        make_plan(pages, previous, latest=current)
    apply_plan(pages, files)
    with pytest.raises(ValueError, match="older or conflicting"):
        make_plan(pages, previous)


def test_legacy_representative_tree_also_expires_on_rollover(pages):
    previous = state_bundle()
    old_tree = tree_record(previous)
    apply_plan(pages, make_plan(pages, previous, old_tree))
    current = release(state_bundle(generation=0, parent=previous["state_sha256"]), "2026.2")
    files = make_plan(pages, current)
    assert entry(files)["tree_status"] == "unavailable"
    assert b'id="payload"' not in files["candidates/alphatorquevirus.html"]
    with pytest.raises(ValueError, match="version differs"):
        make_plan(pages, current, old_tree)


@pytest.mark.parametrize("earlier,later", [("2026.9", "2026.10"), ("2026.2.rc2", "2026.2.rc10"),
                                           ("2026.2.rc10", "2026.2")])
def test_queued_results_compare_releases_numerically_before_generations(tmp_path, monkeypatch, earlier, later):
    source = release(state_bundle(generation=42, parent="e" * 64), earlier)
    current = release(state_bundle(generation=0, parent=source["state_sha256"]), later)

    class Service:
        def git(self, *args):
            return b""

    monkeypatch.setattr(site, "Publisher", lambda repo: Service())
    monkeypatch.setattr(site, "_state_at", lambda service, ref, genus: source if ref == COMMIT else current)
    assert site.publish_candidates(tmp_path, tmp_path, COMMIT, genera=[GENUS],
                                   allow_superseded=True, dry_run=False) is None
    with pytest.raises(ValueError, match="state changed"):
        site.publish_candidates(tmp_path, tmp_path, COMMIT, genera=[GENUS], allow_superseded=False)
    source, current = current, source
    with pytest.raises(ValueError, match="state changed"):
        site.publish_candidates(tmp_path, tmp_path, COMMIT, genera=[GENUS], allow_superseded=True)
