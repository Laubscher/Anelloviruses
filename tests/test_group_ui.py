"""Grouped navigation retains the complete tree and existing mutation data."""

import base64
import copy
import gzip
import json
from pathlib import Path
import re
import shutil
import subprocess
from zipfile import ZipFile

import pytest

from scanellome_db.config import PRERELEASE_GENERA
from scanellome_db.visualization.render_pages import COLORS, TREE_GENERA, cards, render


HERE = Path(__file__).parents[1] / "scanellome_db/visualization"


def grouped_record():
    def tip(name, group, species):
        return {
            "name": name,
            "node_attrs": {
                "group": {"value": group},
                "species": {"value": species},
            },
        }

    return {
        "json": {
            "tree": {
                "name": "root",
                "children": [
                    {"name": "left", "children": [tip("AC1", "A", "homin21%24"), tip("AC2", "B", "homin15")]},
                    tip("AC3", "A", "homin21%24"),
                ],
            }
        }
    }


def run_js(code):
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    return json.loads(subprocess.check_output(["node", "-e", code], text=True))


def test_group_selection_keeps_non_monophyletic_tips_and_tree():
    client = (HERE / "client.js").read_text()
    helpers = client[client.index("function treeTraits("):client.index("function escapeHTML(")]
    record = grouped_record()
    result = run_js(
        helpers + "\nconst record=" + json.dumps(record) + ";\n"
        "const before=JSON.stringify(record); const traits=treeTraits(record);\n"
        "console.log(JSON.stringify({"
        "groups:[...traits.groups].map(([name,row])=>[name,row.count]),"
        "species:[...groupSpecies(traits,'A')],"
        "multiple:[...groupSpecies(traits,'A,B')],"
        "full:navigationQuery('',''),"
        "selected:navigationQuery('A','homin21%24'),"
        "unchanged:before===JSON.stringify(record)}));"
    )
    assert dict(result["groups"]) == {"A": 2, "B": 1}
    assert result["species"] == [["homin21%24", 2]]
    assert dict(result["multiple"]) == {"homin21%24": 2, "homin15": 1}
    assert result["full"] == "?lang=en&c=group"
    assert result["selected"] == "?lang=en&f_group=A&f_species=homin21%2524&c=species"
    assert result["unchanged"]


def test_group_navigation_is_optional_for_existing_small_trees():
    client = (HERE / "client.js").read_text()
    helpers = client[client.index("function treeTraits("):client.index("function escapeHTML(")]
    record = grouped_record()
    for node in (record["json"]["tree"]["children"][0]["children"] + record["json"]["tree"]["children"][1:]):
        del node["node_attrs"]["group"]
    result = run_js(
        helpers + "\nconst record=" + json.dumps(record) + ";\n"
        "const traits=treeTraits(record);console.log(JSON.stringify({"
        "groups:traits.groups.size,query:navigationQuery('','',traits.groups.size>0)}));"
    )
    assert result == {"groups": 0, "query": "?lang=en"}


def test_selecting_group_passes_full_tree_and_same_mutations_to_reader():
    record = grouped_record()
    record.update(
        name="Alphatorquevirus", version="2026.1", repVersion="2026.1",
        revision="a" * 40, species={"homin21%24": 2, "homin15": 1},
        n=3, r=1, unique=3, aligner="7.490", method="FFT-NS-2", fasttree="2.1.11",
    )
    record["json"]["meta"] = {"title": "Alphatorquevirus"}
    table = {"columns": [[4, 4], [12, 12]], "nodes": {"AC1": [[[4, ["A4G"]]], [[4, ["A4G"]]]]} }
    code = r"""
const fs=require('fs'),vm=require('vm');
const record=@@RECORD@@,table=@@TABLE@@;
const encoded=require('zlib').gzipSync(JSON.stringify(table)).toString('base64');
const elements=new Map();
function element(id){
 if(!elements.has(id))elements.set(id,{id,hidden:false,value:'',textContent:'',options:[],
  setAttribute(){},addEventListener(){},replaceChildren(...rows){this.options=rows},
  add(row){this.options.push(row)}});
 return elements.get(id);
}
element('payload').textContent=JSON.stringify({mode:'tree',initial:'alpha',sets:{alpha:record}});
element('comparison-data').textContent=JSON.stringify({alpha:encoded});
const document={getElementById:element,documentElement:{outerHTML:'<html></html>'},
 createElement(){return {textContent:'',get innerHTML(){return this.textContent.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')}}},querySelectorAll(){return []}};
const packed=fs.readFileSync(@@READER@@,'utf8').match(/window.SCAN_READER="([^"]+)"/)[1];
const context={document,console,URL,URLSearchParams,Blob,Response,DecompressionStream,Uint8Array,
 atob,setTimeout,Option:function(text,value){this.text=text;this.value=value},addEventListener(){},
 window:{SCAN_READER:packed},location:{}};
const client=fs.readFileSync(@@CLIENT@@,'utf8').replace(/\nroute\(\);\s*$/,'\n');
vm.runInNewContext(client+'\n'+String.raw`(async()=>{
 await display('alpha',{group:'A',species:'homin21%24'});
 const html=reader.srcdoc;
 const data=JSON.parse(html.match(/id="auspice-dataset">([^<]+)<\/script>/)[1]);
 const calls=JSON.parse(html.match(/id="scan-comparisons">([^<]+)<\/script>/)[1]);
 const navigation=JSON.parse(html.match(/id="scan-navigation">([^<]+)<\/script>/)[1]);
 console.log(JSON.stringify({data,calls,navigation,groupHidden:el('groupNavigation').hidden}));
})().catch(error=>{console.error(error);process.exitCode=1});`,{...context,process});
"""
    code = (code.replace("@@RECORD@@", json.dumps(record))
            .replace("@@TABLE@@", json.dumps(table))
            .replace("@@READER@@", json.dumps(str(HERE / "reader.js")))
            .replace("@@CLIENT@@", json.dumps(str(HERE / "client.js"))))
    result = run_js(code)
    assert result["data"] == record["json"]
    assert result["calls"] == table
    assert result["navigation"]["query"] == "?lang=en&f_group=A&f_species=homin21%2524&c=species"
    assert not result["groupHidden"]


def test_catalog_prepares_three_pending_genera_without_links(tmp_path):
    sets = json.loads((HERE / "initial.json").read_text())
    index = "".join(
        f'<a href="https://github.com/Laubscher/Anelloviruses/releases/tag/{name}_2025.3">{name}</a>'
        for name in COLORS
    )
    page = render(tmp_path, "catalog", sets, index=index)
    assert tuple(PRERELEASE_GENERA) == TREE_GENERA
    for name in TREE_GENERA[:3]:
        key = name.lower()
        assert f'data-pending-key="{key}"' in page
        assert f'href="phylogeny/{key}.html"' not in page
    for name in TREE_GENERA[3:]:
        assert f'href="phylogeny/{name.lower()}.html"' in page
    assert "Tree not yet published" in page


def test_grouped_genus_can_render_without_other_unpublished_trees(tmp_path):
    record = copy.deepcopy(next(iter(json.loads((HERE / "initial.json").read_text()).values())))
    record["name"] = "Alphatorquevirus"
    page = render(tmp_path, "tree", {"alphatorquevirus": record}, "alphatorquevirus")
    payload = json.loads(re.search(r'id="payload">([^<]+)</script>', page)[1])
    assert payload["sets"] == {"alphatorquevirus": record}
    assert 'id="groupPicker"' in page
    from hashlib import sha256
    for filename in ("reader.js", "viewer-source.zip"):
        digest = sha256((HERE / filename).read_bytes()).hexdigest()[:12]
        assert f'{filename}?v={digest}' in page
    assert "Omegatorquevirus" not in page
    assert cards({"alphatorquevirus": record}, False).count('class="tile"') == 1


def test_distributed_reader_and_source_include_current_navigation():
    reader = (HERE / "reader.js").read_text()
    encoded = re.search(r'window.SCAN_READER="([^"]+)"', reader)[1]
    document = gzip.decompress(base64.b64decode(encoded)).decode()
    source = json.loads(re.search(r'id="offline-source">([^<]+)</script>', document)[1])
    assert source["hook.html"] == (HERE / "ui.html").read_text()
    assert 'id="scan-navigation"' in document
    assert "scanellome-navigation" in document
    with ZipFile(HERE / "viewer-source.zip") as archive:
        for name in ("ui.html", "client.js", "shell.html", "render_pages.py", "pack_reader.py"):
            assert archive.read("adapter/" + name) == (HERE / name).read_bytes()


def test_short_species_and_ictv_labels_only_change_the_display():
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    client = (HERE / "client.js").read_text()
    code = client[client.index("function displayDataset("):client.index("function treeTraits(")]
    record = grouped_record()
    record["name"] = "Examplevirus"
    record["json"]["meta"] = {}
    record["json"]["meta"]["colorings"] = [{"key": "species", "title": "SCANellome species",
                                            "scale": [["Examplevirus_homin12", "#345678"]]}]
    record["json"]["tree"]["children"] = [
        {"name": str(i), "node_attrs": {"species": {"value": "Examplevirus_" + value}, "ictv": {"value": status}}}
        for i, (value, status) in enumerate(zip(["homin12", "cerco12", "homin2/3"], ["True", "False", "NA"]))
    ]
    code += "const input=" + json.dumps(record) + ";console.log(JSON.stringify([displayDataset(input),input]));"
    visible, original = json.loads(subprocess.check_output(["node", "-e", code], text=True))
    assert original == record
    tips = [tip["node_attrs"] for tip in visible["tree"]["children"]]
    assert [t["species"]["value"] for t in tips] == ["homin12", "cerco12", "homin2/3"]
    assert [t["ictv"]["value"] for t in tips] == ["Recognized", "Not recognized", "Unknown"]
    assert visible["meta"]["colorings"][0]["scale"] == [["homin12", "#345678"]]
    assert visible["meta"]["colorings"][1]["title"] == "ICTV status"
    assert "ictv" in visible["meta"]["filters"]


def test_isolate_labels_and_hover_preserve_accessions_and_curated_genotypes():
    ui = (HERE / "ui.html").read_text()
    read = ui[ui.index("const scanTips="):ui.index("const scanDiffs=")]
    tooltip = ui[ui.index("function scanHost("):ui.index("window.scanChanges=")]
    result = run_js("""
const tips=['XY1','XY2','XY3','XY4'].map(name=>({name,node_attrs:{accession:name}}));
tips[0].node_attrs.isolate={value:'Shared'};
tips[1].node_attrs.isolate={value:'Shared'};
tips[0].node_attrs.genotype={value:'F1'};
tips[0].node_attrs.representative={value:'Representative'};
tips[1].node_attrs.genotype={value:'n/a'};
tips[3].node_attrs.isolate={value:'Unique'};
const window={SCAN_DATA:{tree:{children:tips},meta:{}}},scanNewAccessions=new Set(),scanIsHeld=()=>false,scanMultiple=()=>false;
const React={createElement:(tag,props,...children)=>children.flat()};
""" + read + tooltip + """
const hover=(i,key='isolate')=>window.scanTipInfo(React,tips[i],key,tips[i].name,{}).flat(Infinity);
console.log(JSON.stringify({meta:window.SCAN_DATA.meta,ids:tips.map(n=>n.name),
 labels:tips.map(n=>n.node_attrs.isolate.value),link:tips[0].node_attrs.url,
 star:hover(0),circle:hover(1),missing:hover(2),byAccession:hover(0,'name')}));
""")
    assert result["meta"]["display_defaults"]["tip_label"] == "isolate"
    assert result["ids"] == ["XY1", "XY2", "XY3", "XY4"]
    assert result["labels"] == ["Shared (XY1)", "Shared (XY2)", "XY3", "Unique"]
    assert result["link"].endswith("/XY1")
    assert result["star"][0] == "Shared" and "XY1" in result["star"]
    assert result["star"][result["star"].index("Genotype") + 1] == "F1"
    assert result["circle"][result["circle"].index("Genotype") + 1] == "Not assigned"
    assert result["missing"][0] == "XY3"
    assert result["byAccession"][0] == "XY1" and "Shared" in result["byAccession"]
