from pathlib import Path

import pytest

from scanellome_db.candidate_pages import encoded, sha256
from scanellome_db.publication import Publisher
from scanellome_db.visualization.sample_info import enrich_tree
from test_candidate_pages import GENUS, make_plan, pages, payload
from test_group_check import three_groups


@pytest.mark.parametrize("table", ["config/sample_metadata.tsv", "config/ictv_exemplars.tsv"])
def test_metadata_table_alone_requests_new_render(repo, table):
    service = Publisher(repo.root)
    service.blob = lambda ref, path: b"metadata" if path == table and ref == "after" else None
    assert service.assets_changed("before", "after")
    for name in ("prerelease-genus.yml", "candidate-site.yml"):
        workflow = Path(__file__).parents[1] / ".github/workflows" / name
        assert f"'{table}'" in workflow.read_text()


def test_display_prefers_curated_host_and_checks_versions():
    tips = [{"name": key, "node_attrs": {"host": {"value": "Kept_host"}}} for key in ("AB123456", "BC234567.1", "CD345678")]
    record = {"json": {"meta": {}, "tree": {"children": tips}}}
    first = dict(collection_date="2018", country="Switzerland", source_host="Origin", isolate="S-10")
    rows = {"AB123456.1": first, "BC234567.2": first, "CD345678.1": first, "CD345678.2": first}
    history = {"BC234567": dict(accession_version="BC234567.2", collection_date="2015", country="France")}
    for _ in range(2):
        enrich_tree(record, rows, history)
    assert record["json"]["meta"]["filters"] == ["host", "country", "collection_date"]
    assert [tip["node_attrs"]["country"]["value"] for tip in tips] == ["Switzerland", "NA", "NA"]
    assert [tip["node_attrs"].get("isolate") for tip in tips] == [{"value": "S-10"}, None, None]
    assert all(tip["node_attrs"]["host"]["value"] == "Kept_host" for tip in tips)
    assert tips[0]["node_attrs"]["source_host"]["value"] == "Origin"


def test_whole_and_group_views_use_verified_descriptors(pages):
    bundle, trees = three_groups()
    files = bundle["files"]
    samples = {"XY100002.1": dict(source_host="Origin", country="Switzerland", collection_date="2017", isolate="A 17")}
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
        assert attrs["XY100002"]["isolate"]["value"] == "A 17"
        assert attrs["XY100002"]["genotype"]["value"] == "n/a"
        assert attrs["XY100002"]["country"]["value"] == "Switzerland"
        assert attrs["XY100002"]["collection_date"]["value"] == "2017"
        assert attrs["XY100001"]["country"]["value"] == "NA"
        assert b'id="annotationSubject"' in page
    files["samples.json"] = b"{}"
    with pytest.raises(ValueError, match="checksum mismatch"):
        make_plan(pages, bundle, trees)


def test_isolates_follow_versions_and_never_replace_tip_names():
    names = ("AB123456", "BC234567.1", "CD345678", "DE456789", "EF567890")
    tips = [{"name": key, "node_attrs": {"isolate": {"value": "old"}}} for key in names]
    record = {"json": {"meta": {}, "tree": {"children": tips}}}
    history = {key.split(".")[0]: {"accession_version": key.split(".")[0] + ".1", "isolate": "Shared"}
               for key in names}
    rows = {"AB123456.1": {"isolate": "New label"}, "CD345678.1": {"isolate": "NA"},
            "DE456789.2": {}, "EF567890.1": {}, "EF567890.2": {}}
    enrich_tree(record, rows, history)
    assert [tip["name"] for tip in tips] == list(names)
    assert [tip["node_attrs"].get("isolate", {}).get("value") for tip in tips] == [
        "New label", "Shared", "Shared", None, None
    ]
    assert "isolate" not in record["json"]["meta"]["filters"]
    assert not any(c["key"] == "isolate" for c in record["json"]["meta"]["colorings"])


def test_legacy_candidate_genotype_and_isolate_match_its_snapshot(pages):
    from test_candidate_pages import state_bundle, tree_record
    bundle = state_bundle()
    files = bundle["files"]
    files["representatives.fasta"] = files["representatives.fasta"].replace(b"GENOTYPE=n/a", b"GENOTYPE=Gt11")
    files["samples.json"] = encoded({"XY100001.1": dict(
        source_host="Origin", country="NA", collection_date="NA", isolate="A 17"
    )})
    bundle["state"].update(representatives_sha256=sha256(files["representatives.fasta"]),
                           samples_sha256=sha256(files["samples.json"]))
    files["state.json"] = encoded(bundle["state"])
    bundle["state_sha256"] = sha256(files["state.json"])
    result = make_plan(pages, bundle, tree_record(bundle))
    data = payload(result["candidates/alphatorquevirus.html"])["sets"][GENUS.lower()]["json"]
    tip = data["tree"]["children"][0]
    assert tip["name"] == "XY100001"
    assert tip["node_attrs"]["genotype"]["value"] == "Gt11"
    assert tip["node_attrs"]["isolate"]["value"] == "A 17"
    assert "genotype" in data["meta"]["filters"]


def test_reused_group_refreshes_isolate_without_changing_genotype_or_identity(pages):
    from test_candidate_pages import COMMIT, apply_plan, plan
    bundle, trees = three_groups()
    apply_plan(pages, make_plan(pages, bundle, trees))
    result = plan(pages, {GENUS: bundle}, {}, latest_states={GENUS: bundle}, producer_commit=COMMIT,
                  history={"XY100002": {"accession_version": "XY100002.1", "isolate": "LAB-42"}})
    data = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    tip = next(node for node in data["json"]["tree"]["children"] if node["name"] == "XY100002")
    assert tip["node_attrs"]["isolate"]["value"] == "LAB-42"
    assert tip["node_attrs"]["genotype"]["value"] == data["proposed_metadata"]["XY100002"]["GENOTYPE"]
    assert data["newick"] == trees["groups"]["A"]["newick"]


def test_exemplar_marks_require_the_matching_star(tmp_path):
    from copy import deepcopy
    from scanellome_db.visualization.sample_info import mark_exemplars

    table = tmp_path / "config/ictv_exemplars.tsv"
    table.parent.mkdir()
    table.write_text(
        "genus\tictv_species\taccession\taction\treplaces\treason\n"
        f"{GENUS}\t{GENUS} a\tXY1\tprefer\t\tlisted\n"
        f"{GENUS}\t{GENUS} b\tXY2\treplace\tXY3\tlisted\n"
        f"{GENUS}\t{GENUS} c\tXY4\texception\t\ton hold\n"
        f"{GENUS}\t{GENUS} d\tXY5\tprefer\t\tlisted\n"
        f"{GENUS}\t{GENUS} e\tXY6\tprefer\t\tlisted\n"
        "Betatorquevirus\tBetatorquevirus f\tXY7\tprefer\t\tlisted\n"
    )
    tips = [{"name": name, "node_attrs": {"representative": {"value": "Representative"},
                                         "group": {"value": "E"}, "ictv": {"value": "True"}}}
            for name in ("XY1.2", "XY2", "XY3", "XY4", "XY5", "XY6", "XY7", "XY8")]
    tips[4]["node_attrs"]["representative"]["value"] = "Other accession"
    tips[5]["node_attrs"]["review_status"] = {"value": "multiple_species"}
    record = {"name": GENUS, "json": {"tree": {"children": tips}}}
    original = deepcopy(record)
    mark_exemplars(record, str(tmp_path))
    assert record == dict(original, exemplars=["XY1.2", "XY2"])
    table.unlink()
    mark_exemplars(record, tmp_path)
    assert record == original


def test_exemplar_refresh_preserves_candidate_tree(pages, tmp_path):
    from test_candidate_pages import COMMIT, apply_plan, plan
    from scanellome_db.github_auth import refresh_pages

    table = tmp_path / "config/ictv_exemplars.tsv"
    table.parent.mkdir(exist_ok=True)
    table.write_text("genus\tictv_species\taccession\taction\treplaces\treason\n"
                     f"{GENUS}\t{GENUS} a\tXY100001\tprefer\t\tlisted\n")
    bundle, trees = three_groups()
    result = plan(pages, {GENUS: bundle}, {GENUS: trees}, latest_states={GENUS: bundle},
                  producer_commit=COMMIT, repo=tmp_path)
    page = "candidates/alphatorquevirus-a.html"
    before = payload(result[page])["sets"][GENUS.lower()]
    assert before["exemplars"] == ["XY100001"]
    apply_plan(pages, result)
    table.write_text(table.read_text().replace("prefer", "exception"))
    updated = refresh_pages(pages, current_states={GENUS: bundle["files"]["state.json"]}, repo=tmp_path)
    after = payload(updated[page])["sets"][GENUS.lower()]
    assert "exemplars" not in after
    assert after["json"] == before["json"]
    assert after["newick"] == before["newick"]
