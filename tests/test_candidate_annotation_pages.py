"""Candidate editing uses the published state and explicit representative coverage."""

from copy import deepcopy
import json

import pytest

from scanellome_db.candidate_pages import encoded, sha256, validate_state
from test_candidate_pages import (
    GENUS, apply_plan, make_plan, pages, payload, snapshot_bundle, snapshot_tree,
    state_bundle, tree_record,
)


def rewrite_state(bundle):
    bundle["files"]["state.json"] = encoded(bundle["state"])
    bundle["state_sha256"] = sha256(bundle["files"]["state.json"])


def test_public_group_editor_uses_authoritative_clusters_and_publishes_receipts(pages):
    bundle = snapshot_bundle()
    tree = snapshot_tree(bundle, "A")
    tree["annotation_context"] = {"clusters": {"FAKE": {"members": ["XY100003"]}}}
    result = make_plan(pages, bundle, {"groups": {"A": tree}})
    record = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    context = record["annotation_context"]
    assert context["state_sha256"] == bundle["state_sha256"]
    assert set(context["clusters"]) == {"XY100001"}
    assert context["clusters"]["XY100001"]["members"] == ["XY100001", "XY100002"]
    assert context["clusters"]["XY100001"]["count"] == 2
    assert context["clusters"]["XY100001"]["genotype"] == "n/a"
    all_context = json.loads(result["candidates/alphatorquevirus/annotation_context.json"])
    assert set(all_context["clusters"]) == {"XY100001", "XY100003"}
    assert result["candidates/alphatorquevirus/members.json"] == bundle["files"]["members.json"]


def test_missing_coverage_keeps_tree_visible_but_disables_editor(pages):
    bundle = snapshot_bundle()
    members = json.loads(bundle["files"]["members.json"])
    members.pop("XY100002")
    bundle["files"]["members.json"] = encoded(members)
    bundle["state"]["members_sha256"] = sha256(bundle["files"]["members.json"])
    rewrite_state(bundle)
    result = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    record = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert "annotation_context" not in record
    assert record["annotation_error"]
    assert json.loads(result["candidates/alphatorquevirus/annotation_context.json"])["available"] is False


def test_optional_annotation_file_is_verified_and_kept_in_pages(pages):
    bundle = snapshot_bundle()
    ledger = dict(schema="scanellome-candidate-annotations-v1", genus=GENUS,
                  rules={}, requests={}, conflicts={}, applied={})
    bundle["files"]["annotations.json"] = encoded(ledger)
    bundle["state"]["annotations_sha256"] = sha256(bundle["files"]["annotations.json"])
    rewrite_state(bundle)
    result = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    assert result["candidates/alphatorquevirus/annotations.json"] == bundle["files"]["annotations.json"]
    bad = deepcopy(bundle)
    bad["files"]["annotations.json"] += b"\n"
    with pytest.raises(ValueError, match="checksum"):
        validate_state(GENUS, bad)


def test_spoofed_genotype_tip_is_rejected_even_when_annotations_match(pages):
    bundle = snapshot_bundle()
    tree = snapshot_tree(bundle, "A")
    tree["json"]["tree"]["children"][0]["node_attrs"]["genotype"]["value"] = "A99"
    with pytest.raises(ValueError, match="genotype differs"):
        make_plan(pages, bundle, {"groups": {"A": tree}})


def test_old_representative_only_tree_cannot_carry_an_editor(pages):
    bundle = state_bundle()
    tree = tree_record(bundle)
    tree["annotation_context"] = {"clusters": {"XY100001": {"members": ["XY100001"]}}}
    result = make_plan(pages, bundle, tree)
    assert "annotation_context" not in payload(result["candidates/alphatorquevirus.html"])["sets"][GENUS.lower()]


def test_cached_current_tree_receives_latest_state_context(pages):
    first = snapshot_bundle()
    apply_plan(pages, make_plan(pages, first, {"groups": {"A": snapshot_tree(first, "A")}}))
    second = snapshot_bundle(generation=2, parent=first["state_sha256"])
    result = make_plan(pages, second)
    record = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert record["candidate_snapshot"]["generation"] == 1
    assert record["annotation_context"]["generation"] == 2
    assert record["annotation_context"]["state_sha256"] == second["state_sha256"]
