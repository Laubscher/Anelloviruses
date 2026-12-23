"""The tree keeps the specimen label compact and the source evidence on click."""

import base64
import gzip
import json
import re

from test_group_ui import HERE, run_js


def test_specimen_tooltip_and_source_panel():
    hook = (HERE / "ui.html").read_text()
    source = hook[hook.index("const scanTips="):hook.index("const scanDiffs=")]
    source += hook[hook.index("function scanHost("):hook.index("let scanFocus=")]
    data = run_js(r"""
const node={name:'XY001',node_attrs:{accession:'XY001',specimen_version:{value:'XY001.2'},host:{value:'Homo_sapiens'},country:{value:'Italy'}}};
const window={innerWidth:1100,innerHeight:700,SCAN_DATA:{tree:node,meta:{}}};
const scanNavigation={},scanIsHeld=()=>false,scanMultiple=()=>false,scanNewAccessions=new Set();
const React={createElement:(tag,props,...children)=>({tag,props,children})};
""" + source + r"""
const labels=r=>r?.children?r.children.flatMap(labels):typeof r==='string'?[r]:[];
const links=r=>r?.tag==='a'?[r.props.href]:r?.children?.flatMap(links)||[];
const hover=()=>labels(window.scanTipInfo(React,node,'name',node.name,{}));
const panel=()=>scanSample(React,node,null);
const missing=hover(),empty=labels(panel());
const a=node.node_attrs;
a.sample_type={value:'NA'};
const na=hover();
Object.assign(a,{sample_type:{value:'Plasma'},isolation_source:{value:'blood plasma'},
 tissue_type:{value:'blood'},specimen_ref_ids:{value:'s p p x unknown'},
 biosample:{value:'SAMN009 SAMN009 not-an-id'},bioproject:{value:'PRJNA456'}});
window.SCAN_DATA.specimen_references={
 s:{kind:'submission',authors:['Depositor A'],submission_date:'2019-12-15',journal:'Street address'},
 p:{kind:'publication',authors:['Author B','Author C'],title:'Article',pubmed:'123',doi:'10.1234/abc'},
 x:{kind:'unpublished',title:'Other',pubmed:'123/fake',doi:'javascript:alert(1)'}};
const wide=hover();
let tight=false;
const fit=bottom=>fitSpecimenRow({closest:()=>({style:{},getBoundingClientRect:()=>({bottom,right:500,left:20})}),
 removeAttribute:()=>{tight=false},setAttribute:()=>{tight=true}});
fit(750);const clipped=tight;fit(600);
window.innerWidth=360;
const narrow=hover(),details=labels(panel()),urls=links(panel());
node.children=[{}];
console.log(JSON.stringify({missing,empty,na,wide,narrow,details,urls,clipped,tight,internal:panel(),url:a.url}));
""")
    assert data["url"] == "https://www.ncbi.nlm.nih.gov/nuccore/XY001.2"
    assert data["missing"] == data["na"] == data["narrow"]
    assert "Sample type" not in data["missing"] and "Sources and credits" not in data["empty"]
    assert data["wide"][-6:] == ["Host", "Homo sapiens", "Sample type", "Plasma", "Origin", "Italy"]
    assert "Article" not in data["wide"] and "blood plasma" not in data["wide"]
    assert data["clipped"] and not data["tight"] and data["internal"] is None
    details = data["details"]
    assert "blood plasma" in details and "blood" in details and "Plasma" in details
    assert details.count("Article") == 1 and "Street address" not in details
    assert "Submitted by — Depositor A" in details and "Authors — Author B / Author C" in details
    assert data["urls"] == [
        "https://www.ncbi.nlm.nih.gov/biosample/SAMN009", "https://www.ncbi.nlm.nih.gov/bioproject/PRJNA456",
        "https://doi.org/10.1234/abc", "https://pubmed.ncbi.nlm.nih.gov/123/",
    ]


def test_distributed_reader_uses_new_hook_without_duplicate_trait_rows():
    packed = (HERE / "reader.js").read_text()
    plain = gzip.decompress(base64.b64decode(re.search(r'window.SCAN_READER="([^"]+)"', packed)[1])).decode()
    source = json.loads(re.search(r'id="offline-source">([^<]+)</script>', plain)[1])
    assert source["hook.html"] == (HERE / "ui.html").read_text()
    assert source["bundle.py"] == (HERE / "viewer.py").read_text()
    assert plain.count('"collection_date","sample_type"].includes(') == 2
    assert plain.count('"sample_type","isolation_source","tissue_type","specimen_ref_ids","biosample","bioproject","biosample_source","biosample_tissue","specimen_version"]') == 2


def test_unclassified_sample_is_searchable_and_exported_separately_from_edits():
    from test_unclassified_client import simulate
    result = simulate(r"""
const copy = {...row, sample_type: 'Plasma'};
const source = [api.prepare(row), api.prepare(copy)];
console.log(JSON.stringify({
  match: api.filter(source, {search:'plasma'}, 'length', false).length,
  tsv: api.download([copy], 'meta'),
  unchanged: JSON.stringify(api.value(row)) === JSON.stringify(api.value(copy))
}));
""")
    headings, row = [line.split("\t") for line in result["tsv"].splitlines()]
    assert dict(zip(headings, row, strict=True))["sample_type"] == "Plasma"
    assert result["match"] == 1 and result["unchanged"]
