from copy import deepcopy
import json
from pathlib import Path
import subprocess
import yaml

from scanellome_db.candidate_pages import plan, encoded, sha256
from scanellome_db.github_auth import refresh_pages
from scanellome_db.specimen_view import display_index, enrich_specimens, candidate_references, reference_link
from scanellome_db.specimen_store import TABLE, _line
from test_candidate_pages import GENUS, COMMIT, apply_plan, pages, payload
from test_group_check import three_groups


def specimen(name="XY100002.1"):
    ref = dict(title="Direct Submission", kind="submission", authors=["Name,A."],
               journal="", doi="", pubmed="", consortium="", submission_date="2026-05-20")
    return dict(accession_version=name, sample_type="Plasma", isolation_source=["blood plasma"],
                tissue_type=[], references=[ref], biosample=[], bioproject=[])


def tip(name):
    return {"name": name, "node_attrs": {"host": {"value": "Recorded host"}}}


def test_version_resolved_once_and_never_copied_from_representative():
    nodes = [tip(key) for key in ("AB01.1", "AB02.2", "AB03", "AB04", "AB05", "AB06")]
    data = {"tree": {"children": nodes, "node_attrs": {}}, "meta": {"filters": ["host"]}}
    samples = dict.fromkeys(["AB03.2", "AB04.1", "AB04.2", "AB06.1"])
    history = {f"AB0{i}": {"accession_version": f"AB0{i}.1"} for i in range(1,6)}
    index = {f"AB0{i}.1": specimen(f"AB0{i}.1") for i in range(1,7)}
    for _ in range(2):
        enrich_specimens({"json": data}, index, samples, history)
    assert [n["node_attrs"].get("sample_type", {}).get("value") for n in nodes] == [
        "Plasma", None, None, None, "Plasma", "Plasma"]
    assert data["tree"]["node_attrs"] == {}
    assert len(data["specimen_references"]) == 1
    assert data["meta"]["filters"] == ["host", "sample_type"]
    assert data["meta"]["colorings"] == [{"key":"sample_type","title":"Sample type","type":"categorical"}]
    enrich_specimens({"json": data}, {}, samples, history)
    assert "specimen_references" not in data and data["meta"]["filters"] == ["host"]
    assert all(n["node_attrs"] == {"host": {"value":"Recorded host"}} for n in nodes)


def test_tree_refresh_keeps_candidate_and_topology_intact(pages, tmp_path):
    bundle, trees = three_groups()
    files = bundle["files"]
    files["samples.json"] = encoded({"XY100002.1": dict(source_host="Original", country="Canada",
                                                        collection_date="2017", isolate="S2")})
    bundle["state"]["samples_sha256"] = sha256(files["samples.json"])
    files["state.json"] = encoded(bundle["state"])
    bundle["state_sha256"] = sha256(files["state.json"])
    before = deepcopy(bundle)
    specimens = {"XY100002.1": specimen()}
    output = plan(pages, {GENUS: bundle}, {GENUS: trees}, latest_states={GENUS: bundle},
                  producer_commit=COMMIT, specimens=specimens)
    apply_plan(pages, output)
    specimens["XY100002.1"]["sample_type"] = "Serum"
    changed = refresh_pages(pages, current_states={GENUS: files["state.json"]}, specimens=specimens)
    for group in ("a", "whole"):
        key = f"candidates/alphatorquevirus-{group}.html"
        first, last = [payload(f[key])["sets"][GENUS.lower()] for f in (output, changed)]
        assert first["newick"] == last["newick"] and first["candidate_snapshot"] == last["candidate_snapshot"]
        assert first["json"]["specimen_references"] == last["json"]["specimen_references"]
        assert '"Plasma"' in json.dumps(first["json"])
        assert '"Serum"' in json.dumps(last["json"])
        assert last["json"]["meta"]["filters"].count("sample_type") == 1
    assert before["state"] == bundle["state"] and before["files"] == files
    candidate_references(pages, changed, [], specimens)
    assert changed["candidates/metadata.tsv"].count(b"XY100002.1\t") == 1
    assert changed["candidates/index.html"].count(b'id="specimen-credit"') == 1


def test_curated_study_doi_is_kept_separate_and_versioned(tmp_path):
    (tmp_path / "config").mkdir()
    (tmp_path / TABLE).write_bytes(_line(specimen()))
    (tmp_path / "config/unclassified_sources.tsv").write_text(
        "accession_version\tstudy_label\treported_genus\tdoi\tgenbank_orf1_nt\tpartial\n"
        "XY100002.1\tLabel\t\t10.1234/abc\t1600\t0\n")
    index = display_index(tmp_path)
    row = index["XY100002.1"]
    assert [r["kind"] for r in row["references"]] == ["submission", "study"]
    files = {"candidates/index.html": b"<h1>Candidates</h1>"}
    for _ in range(2):
        candidate_references(tmp_path, files, [{"version":"XY100002.1"}, {"version":"XY100002.2"}], index)
    assert files["candidates/index.html"].count(b'id="specimen-credit"') == 1
    assert b"10.1234/abc" in files["candidates/references.tsv"]
    assert b"XY100002.2" not in files["candidates/metadata.tsv"]
    html = '<footer class="curationCredit">Footer</footer>'
    updated = reference_link(html, True, public=True)
    assert reference_link(updated, True, public=True) == updated and "phylogeny/references.html" in updated
    assert reference_link(updated, False, public=True) == html


def test_taxonomy_only_enriches_matching_tips_on_both_trees():
    from test_group_ui import HERE, run_js
    assert run_js((HERE / "taxonomy.js").read_text() + r"""
const assert=require('node:assert/strict');
const id='a'.repeat(24),sample={sample_type:{value:'Blood'},specimen_ref_ids:{value:id},specimen_version:{value:'A.1'}};
const tree={name:'ROOT',node_attrs:{},children:['A','B','C'].map(name=>({name,node_attrs:{}}))};
tree.children[2].node_attrs.specimen_version={value:'C.2'};
const pair={matched:new Set(['A','C']),specimens:{A:sample,B:sample,C:sample},credits:{[id]:{kind:'study'}},
record:{name:'Example',json:{tree,meta:{title:'Demo',colorings:[]}}},alternate:{tree}};
for(const mode of ['nt','aa']){
 const d=taxonomy.dataset(pair,mode);
 assert.deepEqual(d.tree.children.map(n=>n.node_attrs.sample_type?.value),['Blood',undefined,undefined]);
 assert.equal(d.specimen_references[id].kind,'study');
 assert.deepEqual(d.meta.filters,['sample_type']);
 assert.equal(d.meta.colorings[0].title,'Sample type');
}
assert.equal(tree.children[0].node_attrs.sample_type,undefined);
console.log('true');
""")


def test_optional_collection_is_manual_on_dev_only():
    path = Path(__file__).parents[1] / ".github/workflows/candidate-site.yml"
    spec = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
    assert spec["on"]["workflow_dispatch"]["inputs"]["specimens"]["default"] == "display"
    assert "refs/heads/dev" in spec["jobs"]["publish"]["if"]
    for step in spec["jobs"]["publish"]["steps"]:
        if "specimen" in step.get("run",""):
            assert "workflow_dispatch" in step["if"]
            subprocess.run(["bash", "-n"], input=step["run"], text=True, check=True)


def test_unclassified_type_is_optional_and_escaped():
    from scanellome_db.unclassified_view import render
    row = dict(accession="XY100002", version="XY100002.1", length=1800, host="Homo sapiens")
    assert 'Sample type &nbsp;' not in render([row])
    assert 'Sample type &nbsp; Oral &amp; nasal' in render([{**row, 'sample_type': "Oral & nasal"}])


def test_unclassified_credits_match_the_edited_listing(tmp_path):
    import csv
    row = {"version": "XY100002.1", "host": "base", "country": "initial", "date": "2024",
           "original": {"host": "old", "country": "original", "date": "2025", "isolate": "A"},
           "current": {"metadata": {"host": "edited", "country": "", "date": "2026"}}}
    before = deepcopy(row)
    files = {}
    candidate_references(tmp_path, files, [row], {"XY100002.1": specimen()})
    item, = csv.DictReader(files["candidates/metadata.tsv"].decode().splitlines(), delimiter="\t")
    assert [item[k] for k in ("host", "country", "collection_date", "isolate", "sample_type")] == [
        "edited", "original", "2026", "A", "Plasma"]
    assert row == before
