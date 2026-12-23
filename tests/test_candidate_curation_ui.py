"""Curation works on individual candidate records, independently of cluster edits."""
from test_annotation_ui import HERE, PRELUDE, run_node
from test_candidate_pages import GENUS, make_plan, pages, payload, snapshot_bundle, snapshot_tree
from scanellome_db.visualization.render_pages import render_preview


def test_curate_only_current_candidate_with_verified_members(pages):
    bundle = snapshot_bundle()
    tree = snapshot_tree(bundle, "A")
    tree["curation_context"] = {"eligible": {"MISMATCH": True}}
    plan = make_plan(pages, bundle, {"groups": {"A": tree}})
    page = plan["candidates/alphatorquevirus-a.html"]
    data = payload(page)["sets"][GENUS.lower()]
    context = data["curation_context"]
    assert context["state_sha256"] == bundle["state_sha256"]
    assert set(context["eligible"]) == {"XY100001", "XY100002", "XY100003", "XY100004"}
    assert context["eligible"]["XY100001"][0] == "A"
    assert context["eligible"]["XY100004"][0] == "B"
    assert b'<details id="candidateDetails"><summary>' in page
    assert b'<dialog id="curationDialog"' in page
    assert '<dialog id="curationDialog"' not in render_preview(data, public=False)


SETUP = (HERE / "curation_client.js").read_text() + PRELUDE.replace(
    "/candidate-annotations/Hetorquevirus.json?ref=dev", "/curation/Hetorquevirus/"
) + r"""
const key='d'.repeat(64),curation={schema:'scanellome-candidate-curation-context-v1',
 genus:context.genus,state_sha256:stateHash,eligible:{AC1:['A','label'],AC2:['B','label']},
 withdrawn:['AC3'],cases:{[key]:{status:'signal',species:['Hetorquevirus-hominid1','Betatorquevirus-hominid2']}}};
(async()=>{
 const client=createCandidateAnnotationClient(context,{fetch,crypto,curation});
 await client.connect(token);
"""
END = """
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
"""


def test_withdrawal_does_not_expand_representative_and_recovers_identical_request():
    assert run_node(SETUP + r"""
 const change={action:'withdraw',accessions:['AC1']};
 timeout=true;
 await assert.rejects(client.submitCuration(change));
 const result=await client.submitCuration(change);
 assert.ok(result.recovered);
 const data=JSON.parse(existing);
 assert.deepEqual(data,{schema:'scanellome-candidate-curation-request-v1',request_id:result.request_id,
   expected_state_sha256:stateHash,genus:context.genus,...change});
 assert.equal(savedBody.branch,'dev');
 const puts=calls.filter(c=>c.init.method==='PUT');
 assert.equal(puts.length,1);
 assert.ok(puts[0].url.endsWith('/.github/requests/curation/Hetorquevirus/'+result.request_id+'.json'));
 await assert.rejects(client.submitCuration({action:'withdraw',accessions:['AC2']}));
""" + END)["passed"]


def test_curation_scope_and_stale_state_checks():
    assert run_node(SETUP + r"""
 const release={action:'release',review_id:key,species:'Hetorquevirus-hominid1'};
 assert.deepEqual(curationSelection(curation,release),release);
 for(const action of ['rescreen','exclude'])assert.equal(curationSelection(curation,{action,review_id:key}).species,'');
 assert.deepEqual(curationSelection(curation,{action:'restore',accessions:['AC3']}).accessions,['AC3']);
 assert.deepEqual(curationSelection(curation,{action:'withdraw',accessions:['AC2','AC1']}).accessions,['AC1','AC2']);
 for(const invalid of [{action:'withdraw',accessions:['AC3']},{action:'restore',accessions:['AC1']},
    {...release,species:''},{...release,species:'Betatorquevirus-hominid2'},{...release,species:'Hetorquevirus-hominid3'}]){
   await assert.rejects(client.submitCuration(invalid));
 }
 curation.cases[key].status='incomplete';
 await assert.rejects(client.submitCuration(release),/incomplete/);
 liveState='{"generation":3}\n';
 await assert.rejects(client.submitCuration({action:'rescreen',review_id:key}));
 assert.equal(calls.some(c=>c.init.method==='PUT'),false);
""" + END)["passed"]


def test_projected_menu_is_local_to_the_group_and_current_candidate(pages):
    bundle = snapshot_bundle()
    plan = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    data = payload(plan["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert 'id="unclassifiedPicker"' not in render_preview(data, public=True)
    # Previously generated small genera keep the projected list in provenance only.
    data["curation_context"]["eligible"].pop("XY100002")
    data["provenance"]["candidate_tree"]["curation_overlay"] = ["XY100001", "XY100002", "XY100004"]
    page = render_preview(data, public=True)
    menu = page.split('id="unclassifiedPicker"', 1)[1].split("</select>", 1)[0]
    assert 'value="XY100002"' in menu and 'value="XY100004"' not in menu and 'value="XY100001"' not in menu
    assert 'id="unclassifiedPicker"' not in render_preview(data, public=False)
    data["candidate_publication"]["status"] = "previous"
    assert 'id="unclassifiedPicker"' not in render_preview(data, public=True)


def test_projected_tip_and_menu_share_the_editor_without_opening_ordinary_curation():
    from test_group_ui import run_js

    script = (HERE / "curation_client.js").read_text()
    assert run_js(script + r"""
const assert=require('node:assert/strict');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/hetorquevirus.html'};
const nodes={},el=id=>nodes[id]??={
 value:'',options:[],querySelectorAll:()=>[],classList:{toggle(){}},showModal(){this.open=true},close(){this.open=false;this.onclose()},
 removeAttribute(name){delete this[name]}
};
let receive;
function addEventListener(k,fn){if(k==='message')receive=fn}
const record={name:'Hetorquevirus',json:{tree:{children:[{name:'AC1'}]}},preview:{},
 candidate_publication:{status:'current',state_sha256:'same'},
 curation_context:{state_sha256:'same',eligible:{},starts:{}}};
const picker=el('unclassifiedPicker'),frame=el('unclassifiedFrame'),dialog=el('unclassifiedDialog');
picker.options=[{value:''},{value:'AC1'}];
const reader={contentWindow:{}};
const editor=mountCandidateCuration({el,publicPage:true,getRecord:()=>record,reader,getName:()=>'he',getTicket:()=>3});
const tip=(ticket,type='scanellome-curate',accession='AC1',source=reader.contentWindow)=>
 receive({source,data:{ticket,type,name:'he',accession}});
assert.ok(editor.available()&&!picker.hidden);
tip(2);tip(3,'scanellome-curate','AC1',{});tip(3,'scanellome-curate','AC2');
assert.ok(!dialog.open&&!frame.src);
for(const open of [()=>tip(3),()=>tip(3,'scanellome-edit-host'),()=>{picker.value='AC1';picker.onchange()}]){
 open();
 assert.ok(dialog.open&&!el('curationDialog').open);
 assert.equal(frame.src,'unclassified.html?accession=AC1&embedded=1');
 el('unclassifiedClose').onclick();
 assert.ok(!dialog.open&&!frame.src);
}
record.candidate_publication.state_sha256='different';
tip(3);
assert.ok(picker.hidden&&!frame.src);
console.log(JSON.stringify({passed:true}));
""")["passed"]
