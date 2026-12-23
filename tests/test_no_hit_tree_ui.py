"""No-hit accessions are visible in the full tree without editing the source record."""

from test_group_ui import HERE, run_js


def test_no_hit_label_is_filterable_but_export_keeps_original_traits():
    client = (HERE / "client.js").read_text()
    functions = client[client.index("function displayDataset("):client.index("function treeTraits(")]
    functions += client[client.index("function noHitAccessions("):client.index("function setPreviewInfo(")]
    result = run_js(functions + """
const preview=true;
const attrs={review_status:{value:'no_hit'},group:{value:'Unassigned'},species:{value:'Unassigned'}};
const colorings=['group','species'].map(key=>({key,scale:[['Unassigned','#d60078']]}));
const record={preview:{whole_tree:true,no_hit_accessions:['XY1']},
              json:{meta:{colorings},tree:{name:'XY1',node_attrs:attrs}}};
const before=JSON.stringify(record);
const copy=displayDataset(record);
const filterable=copy.meta.colorings.every(row=>{
 const label=copy.tree.node_attrs[row.key].value;
 return label==='Unclassified (no hit)'&&row.scale[0][0]===label;
});
const unchanged=before===JSON.stringify(record),ids=noHitAccessions(record);
record.preview.whole_tree=false;
console.log(JSON.stringify({unchanged,filterable,ids,groupView:noHitAccessions(record)}));
""")
    assert result == {"unchanged": True, "filterable": True, "ids": ["XY1"], "groupView": []}


def test_no_hit_draws_last_and_only_exposes_the_review_action_when_allowed():
    ui = (HERE / "ui.html").read_text()
    functions = ui[ui.index("const scanIsStar="):ui.index("function placeRims(")]
    functions += ui[ui.index("function scanCurate("):ui.index("function scanHost(")]
    result = run_js("""
const window={SCAN_DATA:{meta:{scanellome:{lifecycle:'candidate',new_accessions:['XY1']}}}};
const document={createElementNS(ns,tag){return {tag,setAttribute(k,v){this[k]=v}}}};
const React={createElement:(name,props,label)=>label};
const scanNavigation={curation:true,annotations:true};
""" + functions + """
const review={n:{name:'XY1',node_attrs:{review_status:{value:'no_hit'}}}};
const rep={n:{name:'XY2',node_attrs:{representative:{value:'Representative'}}}};
const other={n:{name:'XY3'}};
const mark=window.scanTipElement(review);
const order=window.scanTipOrder([review,rep,other]).map(d=>d.n.name);
const readOnly=scanCurate(React,review.n);
scanNavigation.reviewable=['XY1'];
console.log(JSON.stringify({order,shape:mark.tag,status:mark['data-review'],newRim:!!mark['data-candidate'],
 readOnly,review:scanCurate(React,review.n),other:scanCurate(React,other.n),
 genotype:scanEditGenotype(React,review.n)}));
""")
    assert result == {
        "order": ["XY3", "XY2", "XY1"], "shape": "polygon", "status": "no_hit", "newRim": False,
        "readOnly": None, "review": "Review no hit", "other": "Curate accession", "genotype": None,
    }
