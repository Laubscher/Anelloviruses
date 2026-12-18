from pathlib import Path

import pytest

from scanellome_db.candidate_pages import encoded, sha256
from scanellome_db.publication import Publisher
from scanellome_db.visualization.sample_info import enrich_tree
from test_candidate_pages import GENUS, make_plan, pages, payload
from test_group_check import three_groups


def test_sample_table_alone_requests_new_render(repo):
    service = Publisher(repo.root)
    service.blob = lambda ref, path: b"metadata" if path == "config/sample_metadata.tsv" and ref == "after" else None
    assert service.assets_changed("before", "after")
    workflow = Path(__file__).parents[1] / ".github/workflows/prerelease-genus.yml"
    assert "'config/sample_metadata.tsv'" in workflow.read_text()


def test_display_prefers_curated_host_and_checks_versions():
    tips = [{"name": key, "node_attrs": {"host": {"value": "Kept_host"}}} for key in ("AB123456", "BC234567.1", "CD345678")]
    record = {"json": {"meta": {}, "tree": {"children": tips}}}
    first = dict(collection_date="2018", country="Switzerland", source_host="Origin")
    rows = {"AB123456.1": first, "BC234567.2": first, "CD345678.1": first, "CD345678.2": first}
    history = {"BC234567": dict(accession_version="BC234567.2", collection_date="2015", country="France")}
    for _ in range(2):
        enrich_tree(record, rows, history)
    assert record["json"]["meta"]["filters"] == ["host", "country", "collection_date"]
    assert [tip["node_attrs"]["country"]["value"] for tip in tips] == ["Switzerland", "NA", "NA"]
    assert all(tip["node_attrs"]["host"]["value"] == "Kept_host" for tip in tips)
    assert tips[0]["node_attrs"]["source_host"]["value"] == "Origin"


def test_whole_and_group_views_use_verified_descriptors(pages):
    bundle, trees = three_groups()
    files = bundle["files"]
    samples = {"XY100002.1": dict(source_host="Origin", country="Switzerland", collection_date="2017")}
    files["samples.json"] = encoded(samples)
    bundle["state"]["samples_sha256"] = sha256(files["samples.json"])
    files["state.json"] = encoded(bundle["state"])
    bundle["state_sha256"] = sha256(files["state.json"])
    result = make_plan(pages, bundle, trees)
    for suffix in ("a", "whole"):
        page = result["candidates/alphatorquevirus-" + suffix + ".html"]
        view = payload(page)["sets"][GENUS.lower()]
        assert set(view["annotation_context"]["hosts"]) == set(view["proposed_metadata"])
        stack = [view["json"]["tree"]]
        attrs = {}
        while stack:
            node = stack.pop()
            if node.get("children"):
                stack.extend(node["children"])
            else:
                attrs[node["name"]] = node["node_attrs"]
        assert attrs["XY100002"]["host"]["value"] == "Homo_sapiens"
        assert attrs["XY100002"]["country"]["value"] == "Switzerland"
        assert attrs["XY100002"]["collection_date"]["value"] == "2017"
        assert attrs["XY100001"]["country"]["value"] == "NA"
        assert b'id="annotationSubject"' in page
    files["samples.json"] = b"{}"
    with pytest.raises(ValueError, match="checksum mismatch"):
        make_plan(pages, bundle, trees)
