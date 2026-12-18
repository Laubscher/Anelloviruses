"""One account control is published without changing candidate data."""

from pathlib import Path

import pytest

from scanellome_db.github_auth import refresh_pages
from scanellome_db.visualization.render_pages import render_preview
from test_candidate_pages import (
    GENUS, apply_plan, make_plan, pages, payload, snapshot_bundle, snapshot_tree,
)


def public_record(pages):
    bundle = snapshot_bundle()
    files = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    return bundle, files, payload(files["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]


def test_account_is_shared_and_offline_pages_have_no_auth(pages):
    _, _, record = public_record(pages)
    page = render_preview(record, public=True)
    assert page.count('id="githubSignIn"') == 1
    assert '<button id="githubSignIn" type="button">Connect GitHub</button>' in page
    assert 'id="githubSignOut"' in page and 'id="githubAccount"' in page
    assert 'id="annotationAccount"' in page and 'id="curationAccount"' in page
    assert 'id="annotationToken"' not in page and 'id="curationToken"' not in page
    assert "connect-src data: blob: https://api.github.com;" in page
    assert "github_auth" not in payload(page.encode())
    offline = render_preview(record)
    assert 'id="githubSignIn"' not in offline
    assert "function createGitHubSession" not in offline
    assert "connect-src data: blob:;" in offline


def test_public_read_only_preview_can_restore_the_shared_account(pages):
    _, _, record = public_record(pages)
    record.pop("annotation_context", None)
    record.pop("curation_context", None)
    page = render_preview(record, public=True)
    assert 'id="githubSignIn"' in page
    assert "connect-src data: blob: https://api.github.com;" in page
    assert 'id="annotationDialog"' not in page and 'id="curationDialog"' not in page


def test_no_oauth_service_or_callback_is_required(pages):
    bundle, _, _ = public_record(pages)
    files = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    assert "candidates/github-callback.html" not in files
    root = Path(__file__).parents[1]
    assert not (root / ".github/github-auth.json").exists()
    assert not (root / "scanellome_db/visualization/github_callback.html").exists()
    page = files["candidates/alphatorquevirus-a.html"].decode()
    assert "client_secret" not in page and "broker_url" not in page
    assert "github.com/login/oauth" not in page


def test_ui_refresh_preserves_tree_and_all_review_and_sequence_files(pages):
    bundle, files, before = public_record(pages)
    apply_plan(pages, files)
    new = refresh_pages(pages, current_states={GENUS: bundle["files"]["state.json"]})
    after = payload(new["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert before == after
    assert all(path.startswith("candidates/") for path in new)
    assert all(path.endswith((".html", "viewer-source.zip")) for path in new)
    assert "index.html" not in new and "candidates/index.html" not in new
    assert not any(path.endswith((".fasta", ".json", ".tsv")) for path in new)
    assert (pages / "phylogeny/alphatorquevirus.html").read_bytes() == b"published-tree"
    assert (pages / "candidates/alphatorquevirus/state.json").read_bytes() == bundle["files"]["state.json"]


def test_ui_refresh_disables_stale_editors_and_keeps_tree(pages):
    _, files, before = public_record(pages)
    apply_plan(pages, files)
    new = refresh_pages(pages, current_states={GENUS: b"changed-state"})
    document = new["candidates/alphatorquevirus-a.html"]
    after = payload(document)["sets"][GENUS.lower()]
    assert after["json"] == before["json"]
    assert "annotation_context" not in after and "curation_context" not in after
    assert b'id="annotationDialog"' not in document and b'id="curationDialog"' not in document


def test_ui_refresh_rejects_mismatched_public_page_scope(pages):
    bundle, files, _ = public_record(pages)
    apply_plan(pages, files)
    path = pages / "candidates/alphatorquevirus-a.html"
    path.rename(path.with_name("alphatorquevirus-b.html"))
    with pytest.raises(ValueError, match="scope"):
        refresh_pages(pages, current_states={GENUS: bundle["files"]["state.json"]})


def test_ui_workflow_never_runs_sequence_processing_or_release_publication():
    source = (Path(__file__).parents[1] / ".github/workflows/candidate-site.yml").read_text()
    assert "scanellome_db.github_auth --repo . --publish-pages" in source
    assert "publication-db-anellovirus" in source
    assert "cancel-in-progress: false" in source
    assert "workflow_dispatch:" in source
    for forbidden in ("scanellome_db.publication ", "candidate-trees ", "run_database", "mafft", "fasttree"):
        assert forbidden not in source


def test_download_labels_use_genus_totals_in_every_view_and_on_static_refresh(pages):
    bundle, files, _ = public_record(pages)
    current = {GENUS: bundle["files"]["state.json"]}
    catalog = "candidates/index.html"
    genus = "candidates/alphatorquevirus.html"
    group = "candidates/alphatorquevirus-a.html"
    unavailable = "candidates/alphatorquevirus-b.html"
    all_link = 'href="alphatorquevirus/all_sequences.fasta">FASTA - All retained sequences (4)</a>'
    reps_link = 'href="alphatorquevirus/representatives.fasta">FASTA - Cluster representatives only (2)</a>'
    for key in (catalog, genus, group, unavailable):
        text = files[key].decode()
        assert text.count(all_link) == 1 and text.count(reps_link) == 1
    assert b"Whole genus" in files[group]
    originals = {key: files[key] for key in (catalog, genus, unavailable)}
    for key, data in originals.items():
        files[key] = data.decode().replace("FASTA - All retained sequences (4)", "All candidate sequences").replace(
            "FASTA - Cluster representatives only (2)", "Candidate FASTA").encode()
    apply_plan(pages, files)
    refreshed = refresh_pages(pages, current_states=current)
    assert all(refreshed[path] == expected for path, expected in originals.items())
    apply_plan(pages, refreshed)
    assert originals.keys().isdisjoint(refresh_pages(pages, current_states=current))


def test_refresh_updates_isolates_without_recomputing_the_tree(pages, monkeypatch):
    bundle, files, before = public_record(pages)
    apply_plan(pages, files)
    states = {GENUS: bundle["files"]["state.json"]}
    history = {"XY100001": {"accession_version": "XY100001.1", "isolate": "Example"}}
    monkeypatch.setattr("scanellome_db.visualization.render_pages.comparisons",
                        lambda _: pytest.fail("Existing comparison data should be reused"))
    path = "candidates/alphatorquevirus-a.html"
    for value in ("Example", "NA"):
        history["XY100001"]["isolate"] = value
        updated = refresh_pages(pages, current_states=states, history=history)
        after = payload(updated[path])["sets"][GENUS.lower()]
        assert after["newick"] == before["newick"]
        assert after["proposed_metadata"] == before["proposed_metadata"]
        tip = next(t for t in after["json"]["tree"]["children"] if t["name"] == "XY100001")
        assert tip["node_attrs"].get("isolate", {}).get("value", "NA") == value
        apply_plan(pages, updated)
