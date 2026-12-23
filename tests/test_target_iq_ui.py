"""Targeted IQ-TREE requests, review-only output and GitHub submission (no network)."""

import json

import pytest

from scanellome_db.candidate_pages import sha256
from scanellome_db.visualization import dual_trees, render_pages
from test_group_ui import HERE, run_js
from test_iq_whole_pair import prepared


def fast_candidate(tmp_path, generation=3):
    args = prepared(tmp_path)
    manifest = json.loads((tmp_path / "iq.json").read_text())
    for key in ("seed", "sh_alrt", "ufboot"):
        del manifest[key]
    manifest.update(engine="FastTree", version="2.1.11", models=dual_trees.FASTTREE_MODELS)
    for molecule, tree in (("nt", "((A:1,B:1)0.901:0.1,C:1,D:1);"), ("aa", "((A:1,C:1)0.775:0.4,B:1,D:1);")):
        (tmp_path / dual_trees.TREES[molecule]).write_text(tree)
        manifest["tree_sha256"][molecule] = sha256(tree.encode())
    (tmp_path / "iq.json").write_text(json.dumps(manifest))
    record = dual_trees.candidate_record(*args)
    digest = sha256((json.dumps({"generation": generation}, separators=(",", ":")) + "\n").encode())
    record.update(
        preview=dict(input_kind="candidate_sequences", label="Candidate", source_label="snapshot",
                     candidates=2, references=0, whole_tree=True, no_hit_accessions=["C"],
                     multiple_species_accessions=["D"]),
        curation_context=dict(schema="scanellome-candidate-curation-context-v1", genus=record["name"],
                              state_sha256=digest, cases={}, withdrawn=[], eligible={"A": [], "B": [], "OMITTED": []}),
        candidate_publication=dict(status="current", generation=generation, tree_generation=generation, open_review=2,
                                   representatives=1, sequences=2, target_version=record["version"],
                                   state_sha256=digest),
    )
    return record


def test_request_available_only_for_current_editable_candidate(tmp_path):
    record = fast_candidate(tmp_path, generation=0)

    def available(public=True):
        page = render_pages.render_preview(record, public=public)
        assert ('id="targetIQOpen"' in page) == ("function mountTargetIQ(" in page)
        return 'id="targetIQOpen"' in page

    assert available()
    page = render_pages.render_preview(record, public=True)
    assert "Current candidate generation 0. Tree built from generation 0." in page
    assert not available(public=False)
    record["candidate_publication"]["generation"] = -1
    assert not available()
    record["candidate_publication"]["generation"] = 1
    page = render_pages.render_preview(record, public=True)
    assert "Current candidate generation 1. Tree built from generation 0." in page
    record["candidate_publication"]["status"] = "previous"
    assert not available()
    record["candidate_publication"]["status"] = "current"
    record["curation_context"]["state_sha256"] = "a" * 64
    assert not available()
    record.pop("curation_context")
    assert not available()


def test_targeted_offline_view_has_scoped_labels_and_escaped_reason(tmp_path):
    record = dual_trees.candidate_record(*prepared(tmp_path))
    record["preview"] = dict(input_kind="candidate_sequences", label="Targeted IQ-TREE review",
                             source_label="input.fa", candidates=4, references=0, targeted=True,
                             generation=0, reason="Check </script><script>alert(1)</script>",
                             no_hit_accessions=["C"], multiple_species_accessions=["D"])
    page = render_pages.render_preview(record)
    assert "Selected tips only, including pending reviews where indicated." in page
    assert "This tree does not alter assignments." in page
    assert "4 retained sequences + 2 awaiting review" not in page
    assert "Check </script><script>" not in page and 'id="targetIQOpen"' not in page
    js = (HERE / "client.js").read_text()
    result = run_js(js[js.index("function noHitAccessions("):js.index("function treeReview(")] +
                    "\nconst v=" + json.dumps(record) + r""";
const preview=true, treeEngine='IQ-TREE', elements={};
const el=id=>elements[id]??={dataset:{},replaceChildren(){},append(){}};
const escapeHTML=text=>String(text).replaceAll('<','&lt;');
const document={createElement:()=>({append(){}})};
function Option(){}
v.molecule='nt';
setPreviewInfo(v);
console.log(JSON.stringify([el('noHitCount').textContent,el('mt').textContent,el('genusMethods').innerHTML]));
""")
    assert result[0] == "Review (2)" and "generation 0" in result[1]
    assert "&lt;script>" in result[2] and "<script>" not in result[2]
    assert "2 awaiting review" in result[2] and "4 retained" not in result[2]


@pytest.mark.parametrize("generation", [0, 3])
def test_request_tips_bounds_and_state_safe_submission(tmp_path, generation):
    record = fast_candidate(tmp_path, generation)
    code = (HERE / "target_iq.js").read_text() + (HERE / "annotation_client.js").read_text()
    code += "\nconst record=" + json.dumps(record) + ",aa=" + json.dumps(dual_trees.companion(record)["tree"]) + ";"
    result = run_js(code + r"""
const assert=require('node:assert/strict'),crypto=require('node:crypto').webcrypto;
const id=crypto.randomUUID(),ids=targetIQIds('A, B;C\nD'),ctx=record.curation_context;
const build=(tips=ids,reason='  Inspect clade α  ',key=id)=>targetIQRequest(record,tips,reason,key);
const {generation}=record.candidate_publication;
for(const bad of [false,null,'0',-1]){
 record.candidate_publication.generation=bad;
 assert.throws(()=>build(),/current FastTree/);
}
record.candidate_publication.generation=generation;
const branch=tree=>tree.children.find(node=>node.children?.length && node.children.some(n=>n.name==='A'));
assert.deepEqual([...targetIQTips(record.json.tree,branch(record.json.tree).name)].sort(),['A','B']);
assert.deepEqual([...targetIQTips(aa,branch(aa).name)].sort(),['A','C']);
assert.equal(targetIQTips(aa,'missing').size,0);
assert.deepEqual(build().accessions,['A','B','C','D']);
for(const wrong of [['A','B','C'],['A','B','C','C'],['A','B','C','OMITTED'],['A','B','C',aa.name]]){
 assert.throws(()=>build(wrong));
}
const many=Array.from({length:201},(_,i)=>String(i));
assert.equal(targetIQProblem(new Set(many),many.slice(1),'Review'), '');
assert.match(targetIQProblem(new Set(many),many,'Review'),/200/);
assert.throws(()=>build(ids,'Reason','../path'));
assert.equal(build(ids,'🧬'.repeat(500)).reason.length,1000);
for(const reason of ['   ','a'.repeat(501),'bad\0note','bad\ud800note'])assert.throws(()=>build(ids,reason));
const token='fake-token',auth={credential:()=>token,account:()=>'curator',subscribe(){}};
const api='https://api.github.com/repos/Laubscher/Anelloviruses/contents/';
const request=api+'.github/requests/target-iq/'+record.name+'/'+id+'.json';
let state='{}',content='',puts=0;
const response=(status,value)=>({ok:status===200,status,json:async()=>value});
const file=raw=>response(200,{type:'file',encoding:'base64',content:Buffer.from(raw).toString('base64'),sha:'b'.repeat(40)});
async function fetch(url,init){
 assert.equal(init.headers.Authorization,'Bearer '+token);
 if(url===api+'candidates/'+record.name+'/state.json?ref=dev')return file(state);
 if(url===request+'?ref=dev')return content?file(content):response(404);
 assert.equal(init.method,'PUT');assert.equal(url,request);
 puts++;
 const body=JSON.parse(init.body);
 assert.equal(body.branch,'dev');assert.equal(body.sha,undefined);
 content=Buffer.from(body.content,'base64').toString();
 throw new TypeError('Simulated connection failure after commit');
}
(async()=>{
 const client=createCandidateAnnotationClient(ctx,{fetch,crypto,curation:ctx,auth,targetRecord:record});
 const submit=()=>client.submitTargetIQ(ids,'  Inspect clade α  ',id);
 await assert.rejects(submit,/candidate has changed/);assert.equal(puts,0);
 state=JSON.stringify({generation})+'\n';
 await assert.rejects(submit,/could not confirm/);
 assert.equal((await submit()).recovered,true);
 await assert.rejects(()=>client.submitTargetIQ(ids,'New reason',id),/conflicting/);
 assert.equal(puts,1);
 assert.deepEqual(JSON.parse(content),{schema:'scanellome-target-iq-v1',request_id:id,genus:record.name,
  target_version:record.version,generation,expected_state_sha256:ctx.state_sha256,accessions:ids,reason:'Inspect clade α'});
 console.log(JSON.stringify({saved:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result["saved"]


def test_clade_picker_download_and_explicit_review(tmp_path):
    record = fast_candidate(tmp_path)
    code = (HERE / "target_iq.js").read_text() + "\nconst record=" + json.dumps(record) + ";"
    result = run_js(code + r"""
const assert=require('node:assert/strict');
if(!globalThis.crypto)globalThis.crypto=require('node:crypto').webcrypto;
const elements={},el=id=>elements[id]??={value:'',dataset:{},focus(){}};
const dialog={setAttribute(){},showModal(){this.open=true},close(){this.open=false}};
const document={createElement:()=>dialog,body:{append(){}}};
let ticket=1,login='',notify,exported;
const saves=[],auth={subscribe(fn){notify=fn}};
function createCandidateAnnotationClient(){return {account:()=>login,async submitTargetIQ(ids,reason,id){
 saves.push({ids,reason,id});return {url:'https://example.org',request_id:id};
}}}
function save(filename,text){exported=JSON.parse(text);assert.equal(filename,exported.request_id+'.json')}
const picker=mountTargetIQ({auth,el,record,getTicket:()=>ticket,getRecord:()=>record,publicPage:true});
const React={createElement:(tag,props,text)=>({tag,props,text}),cloneElement:(panel,props,button)=>button};
const win={scanChanges:()=>({props:{children:[]}})};
picker.attach(win);
const add=node=>win.scanChanges(React,node).props.onClick();
const ids=el('targetIQIds'),note=el('targetIQReason'),confirm=el('targetIQConfirm'),send=el('targetIQSend');
(async()=>{
 add(record.json.tree.children.find(n=>n.children?.some(child=>child.name==='A')));
 assert.deepEqual(targetIQIds(ids.value).sort(),['A','B']);
 el('targetIQClose').onclick();add({name:'C'});add({name:'A'});add({name:'D'});
 assert.equal(el('targetIQCount').textContent,'4 tips | 2 pending');
 note.value='Check supporting branches';note.oninput();
 assert.equal(send.disabled,true);assert.equal(el('targetIQExport').disabled,false);
 el('targetIQExport').onclick();assert.equal(saves.length,0);
 const original=exported.request_id;
 login='curator';notify();assert.equal(send.disabled,true);
 confirm.checked=true;confirm.onchange();assert.equal(send.disabled,false);
 note.value='Revised reason';note.oninput();assert.equal(confirm.checked,false);
 await send.onclick();assert.equal(saves.length,0);
 confirm.checked=true;confirm.onchange();
 await Promise.all([send.onclick(),send.onclick()]);
 assert.equal(saves.length,1);assert.notEqual(saves[0].id,original);
 assert.equal(el('targetIQArtifact').textContent,'target-iq-'+saves[0].id);
 el('targetIQReset').onclick();assert.equal(ids.value,'');assert.equal(send.disabled,true);
 ticket++;add({name:'A'});assert.equal(ids.value,'');
 console.log(JSON.stringify({ok:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result["ok"]
