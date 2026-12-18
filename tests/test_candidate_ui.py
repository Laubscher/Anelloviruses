"""Standalone candidate previews reuse the complete UI8 tree and comparisons."""

import base64
import copy
import gzip
from html.parser import HTMLParser
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from zipfile import ZipFile

import pytest

from scanellome_db.visualization.comparisons import comparisons
from scanellome_db.visualization.render_pages import render, render_preview


HERE = Path(__file__).parents[1] / "scanellome_db/visualization"


def encoded(text):
    return base64.b64encode(gzip.compress(text.encode(), mtime=0)).decode()


@pytest.fixture
def candidate():
    def tip(name, group, species):
        return {
            "name": name,
            "node_attrs": {
                "div": 0.1,
                "species": {"value": species},
                "group": {"value": group},
                "representative": {"value": "Representative"},
            },
        }

    return {
        "name": "Alphatorquevirus", "version": "2026.1.rc1",
        "repVersion": "2026.1.rc1", "revision": "c" * 40,
        "n": 3, "r": 3, "unique": 3, "species": {"homin1": 2, "homin2": 1},
        "groups": {"A": 2, "B": 1}, "aligner": "7.490",
        "method": "FFT-NS-2", "fasttree": "2.1.11", "alternatives": 0,
        "newick": "((AC1:0.1,AC2:0.1):0.1,AC3:0.2);",
        "json": {
            "version": "v2", "meta": {"title": "Alphatorquevirus candidates"},
            "tree": {
                "name": "root", "node_attrs": {"div": 0}, "children": [
                    {"name": "inner", "node_attrs": {"div": 0.1}, "children": [
                        tip("AC1", "A", "homin1"), tip("AC2", "B", "homin2"),
                    ]},
                    tip("AC3", "A", "homin1"),
                ],
            },
        },
        "fasta": {
            "aa": encoded(">AC1\nM-A\n>AC2\nMRA\n>AC3\nMKA\n"),
            "codons": encoded(">AC1\nATG---GCT\n>AC2\nATGCGTGCT\n>AC3\nATGAAAGCT\n"),
        },
        "preview": {
            "label": "Provisional tree - review required",
            "input_kind": "candidate_representatives", "candidates": 3,
            "references": 0, "source_label": "candidate-export",
        },
    }


def embedded(page, key):
    return json.loads(re.search(r'id="' + key + r'">([^<]+)</script>', page)[1])


class PageLinks(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        self.links.extend(value for key, value in attrs if key in ("src", "href"))


def test_candidate_uses_official_logo(candidate):
    image = base64.b64encode((HERE / "blue.png").read_bytes()).decode()
    page = render_preview(candidate)
    assert f'<div class="brand"><img alt="" src="data:image/png;base64,{image}">' in page
    assert f'<link rel="icon" type="image/png" href="data:image/png;base64,{image}">' in page


def test_preview_is_standalone_and_preserves_inputs(candidate, tmp_path, monkeypatch):
    before = copy.deepcopy(candidate)
    monkeypatch.chdir(tmp_path)
    page = render_preview(candidate)
    assert not list(tmp_path.iterdir())
    assert candidate == before
    assert embedded(page, "payload") == {
        "mode": "preview", "initial": "alphatorquevirus",
        "sets": {"alphatorquevirus": candidate},
    }
    assert embedded(page, "comparison-data") == {"alphatorquevirus": comparisons(candidate)}
    assert 'id="previewNotice"' in page
    assert "Candidate representatives only. This is not a published release." in page
    assert 'id="home" aria-pressed="true" hidden' in page
    assert 'id="catalogue"' not in page
    assert "Full input set" in page
    assert 'window.SCAN_READER="' in page
    assert not re.search(r'<script[^>]+src=', page)
    links = PageLinks()
    links.feed(page)
    assert all(
        value.startswith(("data:", "https:", "#")) or value == "../viewer-source.zip"
        for value in links.links
    )
    assert '<a href="../viewer-source.zip" download>' in page
    assert not re.search(r"@@[A-Z]+@@", page)


@pytest.mark.parametrize("name", ["Omegatorquevirus", "Epsilontorquevirus", "Zetatorquevirus"])
def test_global_only_genera_can_be_reviewed_without_expanding_public_pages(candidate, name, tmp_path):
    candidate["name"] = name
    key = name.lower()
    page = render_preview(candidate)
    assert embedded(page, "payload")["initial"] == key
    with pytest.raises(ValueError, match="Invalid genus"):
        render(tmp_path, "tree", {key: candidate}, key)


def test_preview_rejects_inconsistent_metadata(candidate):
    candidate["preview"]["candidates"] = 4
    with pytest.raises(ValueError, match="counts"):
        render_preview(candidate)
    del candidate["preview"]
    with pytest.raises(ValueError, match="preview metadata"):
        render_preview(candidate)


def test_preview_escapes_source_label(candidate):
    candidate["preview"]["source_label"] = '<script>alert("test")</script>'
    page = render_preview(candidate)
    assert '&lt;script&gt;alert(&quot;test&quot;)&lt;/script&gt;' in page
    assert '<script>alert("test")</script>' not in page


def use_protein_x(candidate):
    candidate["alignment"] = "protein-x"
    candidate["translation"] = {
        "policy": "protein-x",
        "counts": {
            "sequences": 3, "x_codons": 1, "ambiguous_codons": 0,
            "internal_stops": 1, "noncanonical_starts": 1,
            "missing_terminal_stops": 1, "terminal_stops_removed": 2,
        },
        "diagnostics_by_accession": {
            "AC1": [{"code": "internal_stop_masked", "position": 2, "codon": "TAR",
                     "nt_start": 4, "nt_end": 6, "severity": "warning",
                     "detail": "Certain internal stop represented by X for alignment"}],
        },
    }
    candidate["preview"]["warnings"] = [
        "X is an alignment placeholder, not validation of an ORF or classification.",
        "Review noncanonical starts and missing terminal stops.",
    ]
    candidate["fasta"] = {
        "aa": encoded(">AC1\nMXA\n>AC2\nMRA\n>AC3\nMRA\n"),
        "codons": encoded(">AC1\nATGTARGCT\n>AC2\nATGCGTGCT\n>AC3\nATGCGTGCT\n"),
    }


def test_preview_reports_translation_warnings_without_calling_x_mutations(candidate):
    use_protein_x(candidate)
    before = copy.deepcopy(candidate)
    page = render_preview(candidate)
    assert candidate == before
    for label in (
        "X codons: 1", "Certain internal stops: 1", "Noncanonical starts: 1",
        "Missing or unresolved terminal stops: 1", "Review notes (2)",
    ):
        assert label in page
    assert "not validation of an ORF or classification" in page
    record = embedded(page, "payload")["sets"]["alphatorquevirus"]
    assert "TAR" in gzip.decompress(base64.b64decode(record["fasta"]["codons"])).decode()
    table = json.loads(gzip.decompress(base64.b64decode(
        embedded(page, "comparison-data")["alphatorquevirus"]
    )))
    assert table["columns"][0] == [3, 3]
    for comparison in table["nodes"]["AC1"]:
        assert comparison[0] == [2, []]
    assert table["nodes"]["AC2"][0][0] == [3, []]
    for node, pairs in table["nodes"].items():
        if node != table["root"]:
            assert all("X" not in call for pair in pairs for call in pair[0][1])


def test_source_archive_rebuilds_standalone_preview(candidate, tmp_path):
    use_protein_x(candidate)
    source = tmp_path / "viewer-source"
    with ZipFile(HERE / "viewer-source.zip") as archive:
        assert archive.read("adapter/config.py") == (HERE.parent / "config.py").read_bytes()
        archive.extractall(source)
    original = tmp_path / "preview.html"
    original.write_text(render_preview(candidate))
    rebuilt = tmp_path / "regenerated.html"
    subprocess.run(
        [sys.executable, "adapter/pack_reader.py", "auspice"],
        cwd=source, check=True, capture_output=True, text=True,
    )
    subprocess.run(
        [sys.executable, "adapter/rebuild.py", str(original), str(rebuilt)],
        cwd=source, check=True, capture_output=True, text=True,
    )
    page = rebuilt.read_text()
    assert embedded(page, "payload") == embedded(original.read_text(), "payload")
    assert embedded(page, "comparison-data") == embedded(original.read_text(), "comparison-data")
    assert "Certain internal stops: 1" in page
    assert '<a href="../viewer-source.zip" download>' in page


@pytest.mark.parametrize("alignment", ["protein", "protein-x"])
def test_preview_client_keeps_tree_and_mutations_when_selecting_group(candidate, alignment):
    if alignment == "protein-x":
        use_protein_x(candidate)
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    page = render_preview(candidate)
    source = r"""
const fs=require('fs'),vm=require('vm');
const elements=new Map();
function el(id){
 if(!elements.has(id))elements.set(id,{id,hidden:false,value:'',textContent:'',options:[],
  setAttribute(){},addEventListener(){},replaceChildren(...rows){this.options=rows},
  add(row){this.options.push(row)}});
 return elements.get(id);
}
el('payload').textContent=JSON.stringify(__PAYLOAD__);
el('comparison-data').textContent=JSON.stringify(__COMPARISONS__);
const document={getElementById:el,documentElement:{outerHTML:'<html></html>'},
 createElement(){return {textContent:'',get innerHTML(){return this.textContent.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')}}},querySelectorAll(){return []}};
const packed=fs.readFileSync(__READER_PATH__,'utf8').match(/window.SCAN_READER="([^"]+)"/)[1];
const context={document,console,URL,URLSearchParams,Blob,Response,DecompressionStream,Uint8Array,
 atob,setTimeout,Option:function(text,value){this.text=text;this.value=value},addEventListener(){},
 window:{SCAN_READER:packed},location:{},process};
const client=fs.readFileSync(__CLIENT_PATH__,'utf8').replace(/\nroute\(\);\s*$/,'\n');
vm.runInNewContext(client+'\n'+String.raw`(async()=>{
 await display('alphatorquevirus',{group:'A',species:'homin1'});
 const html=reader.srcdoc;
 const data=JSON.parse(html.match(/id="auspice-dataset">([^<]+)<\/script>/)[1]);
 const table=JSON.parse(html.match(/id="scan-comparisons">([^<]+)<\/script>/)[1]);
 const navigation=JSON.parse(html.match(/id="scan-navigation">([^<]+)<\/script>/)[1]);
 console.log(JSON.stringify({data,table,navigation,methods:el('genusMethods').innerHTML,
  title:document.title,filename:filename(),pickerHidden:el('picker').hidden,
  groupHidden:el('groupNavigation').hidden}));
})().catch(error=>{console.error(error);process.exitCode=1});`,context);
"""
    replacements = {
        "__PAYLOAD__": embedded(page, "payload"),
        "__COMPARISONS__": embedded(page, "comparison-data"),
        "__READER_PATH__": str(HERE / "reader.js"),
        "__CLIENT_PATH__": str(HERE / "client.js"),
    }
    for key, value in replacements.items():
        source = source.replace(key, json.dumps(value))
    result = json.loads(subprocess.check_output(["node", "-e", source], text=True))
    assert result["data"] == candidate["json"]
    expected = json.loads(gzip.decompress(base64.b64decode(comparisons(candidate))))
    assert result["table"] == expected
    assert result["navigation"]["query"] == "?lang=en&f_group=A&f_species=homin1&c=species"
    assert "Provisional tree" in result["title"]
    assert result["filename"] == "SCANellome-Alphatorquevirus-2026.1.rc1-preview"
    assert result["pickerHidden"]
    assert not result["groupHidden"]
    assert "candidate-export" in result["methods"]
    assert "not the complete genus database" in result["methods"]
    assert 'href=' not in result["methods"]
    if alignment == "protein-x":
        assert "Only guaranteed terminal stop codons are omitted" in result["methods"]
        assert "X contributes no observed amino-acid state" in result["methods"]
        assert "certain internal stops: 1" in result["methods"]
        assert "noncanonical starts: 1" in result["methods"]
        assert "missing or unresolved terminal stops: 1" in result["methods"]
        assert "inputs.json in the tree output folder" in result["methods"]
    else:
        assert "Strict ORF1 translation was used" in result["methods"]


def sequence_candidate(candidate):
    candidate["preview"].update(input_kind="candidate_sequences", group="A", new_representatives=1)
    candidate["r"] = 2
    candidate["json"]["meta"]["scanellome"] = {"lifecycle": "candidate"}
    tips = candidate["json"]["tree"]["children"][0]["children"] + candidate["json"]["tree"]["children"][1:]
    statuses = ["Published representative", "New candidate representative", "Other accession"]
    for tip, status in zip(tips, statuses):
        tip["node_attrs"]["group"]["value"] = "A"
        tip["node_attrs"]["candidate_status"] = {"value": status}
        tip["node_attrs"]["representative"]["value"] = "Other accession" if status == "Other accession" else "Representative"
    return candidate


def test_all_sequence_candidate_group_has_counts_legend_and_source(candidate):
    sequence_candidate(candidate)
    page = render_preview(candidate)
    assert "All retained sequences in group A" in page
    assert "3 sequences - 2 representatives" in page
    assert 'aria-label="Tree symbols"' in page
    assert "New candidate representative" in page
    assert '<a href="../../viewer-source.zip" download>' in page
    assert "Full group" in page
    assert embedded(page, "payload")["sets"]["alphatorquevirus"] == candidate
    candidate["candidate_publication"] = {
        "generation": 3, "tree_generation": 3, "status": "current",
        "representatives": 12, "open_review": 1,
        "groups": [
            {"group": "A", "href": "alphatorquevirus-a.html", "status": "current"},
            {"group": "B", "href": "alphatorquevirus-b.html", "status": "unavailable"},
        ],
    }
    candidate["preview"]["warnings"] = ["1 review diagnostic(s); see inputs.json."]
    candidate["provenance"] = {"candidate_tree": {"omitted_records": [
        {"accession": "BAD1", "reason": "invalid_frame", "detail": "ORF1 is not in a complete codon frame"},
    ]}}
    page = render_preview(candidate, public=True)
    assert '<a href="alphatorquevirus.html">All groups</a>' in page
    assert '<a href="alphatorquevirus-a.html" aria-current="page">Group A</a>' in page
    assert '<a href="alphatorquevirus-b.html">Group B (unavailable)</a>' in page
    assert '<a href="viewer-source.zip" download>' in page
    assert 'href="alphatorquevirus/representatives.fasta"' in page
    assert 'href="alphatorquevirus/tree_snapshot.json"' in page
    assert "1 retained record(s) omitted from trees for this genus" in page
    assert "BAD1: ORF1 is not in a complete codon frame" in page
    assert "1 review diagnostic(s); see Review and Tree snapshot below." in page


def test_candidate_star_border_is_local_and_preserves_nonrepresentatives():
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    hook = (HERE / "ui.html").read_text()
    helper = hook[hook.index("const scanIsStar="):hook.index("let scheduled=false;")]
    code = r"""
const marks=[];
function element(tag){
 const attrs={},props={},priorities={};
 return {tag,attrs,setAttribute(k,v){attrs[k]=String(v)},getAttribute(k){return attrs[k]??null},
  style:{get strokeWidth(){return props['stroke-width']},getPropertyValue(k){return props[k]},
   getPropertyPriority(k){return priorities[k]},setProperty(k,v,p){props[k]=v;priorities[k]=p}},props};
}
const document={createElementNS(ns,tag){return element(tag)},querySelectorAll(){return marks}};
const window={SCAN_DATA:{meta:{scanellome:{lifecycle:'candidate',new_accessions:['RECENT']}}}};
function tip(name,representative,status){return {n:{name,node_attrs:{representative:{value:representative},candidate_status:{value:status}}}}}
const old=tip('OLD','Representative','Published representative');
const fresh=tip('NEW','Representative','New candidate representative');
const other=tip('OTHER','Other accession','New candidate representative');
__HELPERS__
const recent=tip('RECENT','Other accession','Other accession');
const extra=window.scanTipElement(recent);
const order=window.scanTipOrder([fresh,old,recent,other]).map(d=>d.n.name);
for(const d of [old,fresh,other]){const mark=window.scanTipElement(d);mark.setAttribute('cx',2);mark.setAttribute('cy',4);mark.setAttribute('r',4);if(mark.tag==='path')marks.push(mark)}
placeStars();
const candidate=marks.map(m=>({attrs:m.attrs,props:m.props}));
window.SCAN_DATA.meta={};
const published=window.scanTipElement(fresh);
console.log(JSON.stringify({order,candidate,extra:extra.attrs,publishedCircle:window.scanTipElement(recent).attrs,published:published.attrs,other:window.scanTipElement(other).tag}));
"""
    result = json.loads(subprocess.check_output(["node", "-e", code.replace("__HELPERS__", helper)], text=True))
    assert result["order"] == ["OTHER", "RECENT", "OLD", "NEW"]
    assert result["extra"]["data-candidate"] == "new"
    assert "data-candidate" not in result["publishedCircle"]
    old, fresh = result["candidate"]
    assert "data-candidate" not in old["attrs"]
    assert old["props"]["stroke"] == "black"
    assert old["props"]["stroke-width"] == "0.88px"
    assert fresh["attrs"]["data-candidate"] == "new"
    assert fresh["props"]["stroke"] == "white"
    assert fresh["props"]["stroke-width"] == "1.1px"
    assert old["attrs"]["transform"] == fresh["attrs"]["transform"]
    assert "data-candidate" not in result["published"]
    assert result["other"] == "circle"


def test_source_archive_rebuilds_group_sequence_preview(candidate, tmp_path):
    sequence_candidate(candidate)
    source = tmp_path / "viewer-source"
    with ZipFile(HERE / "viewer-source.zip") as archive:
        archive.extractall(source)
    original = tmp_path / "preview.html"
    original.write_text(render_preview(candidate))
    rebuilt = tmp_path / "regenerated.html"
    subprocess.run([sys.executable, "adapter/pack_reader.py", "auspice"], cwd=source, check=True, capture_output=True)
    subprocess.run([sys.executable, "adapter/rebuild.py", str(original), str(rebuilt)], cwd=source, check=True, capture_output=True)
    page = rebuilt.read_text()
    assert embedded(page, "payload") == embedded(original.read_text(), "payload")
    assert embedded(page, "comparison-data") == embedded(original.read_text(), "comparison-data")
    assert '<a href="../../viewer-source.zip" download>' in page
    assert "All retained sequences in group A" in page
    assert "3 sequences - 2 representatives" in page
