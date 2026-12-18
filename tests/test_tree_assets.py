import base64
import gzip
import hashlib
import json
import re

import pytest

from scanellome_db.candidate_pages import plan
from scanellome_db.candidate_tree_cache import _cached_record
from scanellome_db.github_auth import refresh_pages
from scanellome_db.visualization.comparisons import comparisons
from scanellome_db.visualization.render_pages import render, render_preview
from scanellome_db.visualization.tree_assets import obsolete_assets, restore_alignments
from test_candidate_pages import (
    COMMIT, GENUS, apply_plan, pages, payload, snapshot_bundle, snapshot_tree,
)


def online(pages, bundle, trees):
    return plan(pages, {GENUS: bundle}, {GENUS: {"groups": trees}},
                latest_states={GENUS: bundle}, producer_commit=COMMIT, web=True)


def test_online_candidates_use_one_reader_and_retain_all_exports(pages):
    bundle = snapshot_bundle()
    trees = {k: snapshot_tree(bundle, k) for k in ("A", "B")}
    files = online(pages, bundle, trees)
    apply_plan(pages, files)
    assert list(k for k in files if k.endswith("reader.js")) == ["phylogeny/reader.js"]
    for group, tree in trees.items():
        name = "candidates/alphatorquevirus-" + group.lower() + ".html"
        page = files[name]
        assert b'window.SCAN_READER="' not in page
        assert b'src="../phylogeny/reader.js?v=' in page
        assert b"connect-src data: blob: https://api.github.com 'self'" in page
        original = json.loads(gzip.decompress(base64.b64decode(comparisons(tree))))
        data = json.loads(re.search(rb'id="comparison-data">([^<]+)', page)[1])[GENUS.lower()]
        assert data["root"] == original["root"] and data["columns"] == original["columns"]
        assert "nodes" not in data and "gaps" not in data
        for k, values in data["summary"].items():
            part = data["parts"][values[0]]
            content = files["candidates/" + part["url"].split("?")[0]]
            assert hashlib.sha256(content).hexdigest() == part["sha256"]
            block = json.loads(gzip.decompress(content))
            assert block["nodes"][k] == original["nodes"][k]
            assert block["gaps"][k] == original["gaps"][k]
        restored = _cached_record(pages, GENUS, group)
        assert restored["fasta"] == tree["fasta"] and restored["newick"] == tree["newick"]
        assert b'window.SCAN_READER="' in render_preview(tree).encode()
    rebuilt = online(pages, bundle, {})
    assert not obsolete_assets(pages, rebuilt)
    for group in ("a", "b"):
        name = "candidates/alphatorquevirus-" + group + ".html"
        assert payload(rebuilt[name]) == payload(files[name])


def test_legacy_html_migrates_once_and_checks_downloads(pages, monkeypatch):
    bundle = snapshot_bundle()
    trees = {"A": snapshot_tree(bundle, "A")}
    states = {GENUS: bundle["files"]["state.json"]}
    old = plan(pages, {GENUS: bundle}, {GENUS: {"groups": trees}},
               latest_states={GENUS: bundle}, producer_commit=COMMIT)
    apply_plan(pages, old)
    path = "candidates/alphatorquevirus-a.html"
    monkeypatch.setattr("scanellome_db.visualization.render_pages.comparisons",
                        lambda _: pytest.fail("Existing mutation data was recomputed"))
    first = refresh_pages(pages, current_states=states, web=True)
    apply_plan(pages, first)
    second = refresh_pages(pages, current_states=states, web=True)
    assert second[path] == first[path]
    assert not obsolete_assets(pages, second)
    expected = {name for name in first if name.startswith("candidates/data/alphatorquevirus-a/")}
    assert obsolete_assets(pages, {path: b"Tree unavailable"}) == expected
    target = pages / "candidates/data/alphatorquevirus-a/aa.bin"
    target.write_bytes(b"stale")
    with pytest.raises(ValueError, match="Invalid tree asset"):
        _cached_record(pages, GENUS, "A")
    target.unlink()
    target.symlink_to(pages / "index.html")
    with pytest.raises(ValueError, match="link"):
        _cached_record(pages, GENUS, "A")


def test_public_pages_use_verified_alignment_files(pages):
    tree = snapshot_tree(snapshot_bundle(), "A")
    tree.pop("preview")
    files = {}
    key = GENUS.lower()
    path = pages / "phylogeny" / f"{key}.html"
    page = render(pages, "tree", {key: tree}, key, assets=files).encode()
    assert b'src="reader.js?v=' in page and b"connect-src data: blob: 'self'" in page
    saved = payload(page)["sets"][key]
    assert b'window.SCAN_READER="' not in page
    assert restore_alignments(path, saved, files) == tree
    bad = payload(page)["sets"][key]
    bad["fasta"]["aa"]["url"] = "../wrong"
    with pytest.raises(ValueError, match="Invalid tree asset"):
        restore_alignments(path, bad, files)
