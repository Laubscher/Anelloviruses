"""Direct candidate genotype requests remain scoped, explicit and conflict-safe."""
import copy
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from test_candidate_ui import candidate, embedded
from scanellome_db.visualization.render_pages import render_preview

HERE = Path(__file__).parents[1] / "scanellome_db/visualization"


def run_node(code):
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    source = (HERE / "annotation_client.js").read_text()
    result = subprocess.run(["node", "-e", source + "\n" + code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


PRELUDE = r"""
const assert=require('node:assert/strict'),crypto=require('node:crypto').webcrypto;
const state='{"generation":2}\n',stateHash=require('node:crypto').createHash('sha256').update(state).digest('hex');
const context={schema:'scanellome-candidate-annotation-context-v1',genus:'Hetorquevirus',state_sha256:stateHash,
 generation:2,target_version:'2026.1',request_path:'.github/requests/candidate-annotations/Hetorquevirus.json',
 clusters:{AC1:{representative:'AC1',members:['AC1','AC2'],count:2,cluster_sha256:'a'.repeat(64),genotype:'n/a',genotypes:['n/a'],values:{AC1:'n/a',AC2:'n/a'}}},receipts:{}};
const token='github_pat_'+'x'.repeat(30),calls=[];
let existing=null,liveState=state,putStatus=201,timeout=false,savedBody=null;
const file=raw=>({type:'file',encoding:'base64',sha:'b'.repeat(40),size:Buffer.byteLength(raw),content:Buffer.from(raw).toString('base64')});
const response=(status,value)=>({status,ok:status>=200&&status<300,async json(){return value}});
const fetch=async(url,init)=>{
 calls.push({url,init});
 assert.equal(init.credentials,'omit');assert.equal(init.redirect,'error');assert.equal(init.cache,'no-store');assert.equal(init.referrerPolicy,'no-referrer');
 assert.ok(url.startsWith('https://api.github.com/'));
 if(url==='https://api.github.com/user')return response(200,{login:'curator'});
 if(url==='https://api.github.com/repos/Laubscher/Anelloviruses')return response(200,{full_name:'Laubscher/Anelloviruses',permissions:{push:true}});
 if(url.includes('/state.json?ref=dev'))return response(200,file(liveState));
 if(init.method==='PUT'){
  savedBody=JSON.parse(init.body);
  if(putStatus===201)existing=Buffer.from(savedBody.content,'base64').toString();
  if(timeout){timeout=false;throw new TypeError('network error')}
  return response(putStatus,{commit:{sha:'c'.repeat(40)}});
 }
 if(url.includes('/candidate-annotations/Hetorquevirus.json?ref=dev'))return existing?response(200,file(existing)):response(404,{});
 throw new Error('Unexpected URL');
};
"""


def test_request_saves_exact_cluster_and_no_credentials_in_payload():
    result = run_node(PRELUDE + r"""
(async()=>{
 const client=createCandidateAnnotationClient(context,{fetch,crypto});
 assert.equal(await client.connect(token),'curator');
 const saved=await client.submit([{representative:'AC1',value:'A1'}]);
 const data=JSON.parse(existing);
 assert.deepEqual(data.edits,[{representative:'AC1',field:'GENOTYPE',value:'A1',cluster_sha256:'a'.repeat(64)}]);
 assert.equal(data.base_state_sha256,stateHash);assert.equal(savedBody.branch,'dev');assert.equal(savedBody.sha,undefined);
 assert.equal(existing.includes(token),false);assert.equal(JSON.stringify(saved).includes(token),false);
 assert.ok(saved.url.endsWith('/commit/'+'c'.repeat(40)));
 assert.equal(calls.filter(c=>c.url.includes('/state.json')).length,2);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result["passed"]


@pytest.mark.parametrize("case", ["stale", "pending", "receipt_mismatch", "bad_value", "not_representative"])
def test_stale_pending_or_invalid_edits_never_write(case):
    code = PRELUDE + "\nconst scenario=" + json.dumps(case) + ";\n" + r"""
(async()=>{
 let edits=[{representative:'AC1',value:'A1'}];
 if(scenario==='stale')liveState='{"generation":3}\n';
 if(scenario==='pending'||scenario==='receipt_mismatch')existing='{"request_id":"old"}\n';
 if(scenario==='receipt_mismatch')context.receipts.old={status:'applied',request_sha256:'0'.repeat(64)};
 if(scenario==='bad_value')edits[0].value='<script>';
 if(scenario==='not_representative')edits[0].representative='AC2';
 const client=createCandidateAnnotationClient(context,{fetch,crypto});await client.connect(token);
 await assert.rejects(client.submit(edits));
 assert.equal(calls.some(c=>c.init.method==='PUT'),false);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
"""
    assert run_node(code)["passed"]


def test_handled_request_uses_cas_and_conflict_keeps_same_request():
    assert run_node(PRELUDE + r"""
(async()=>{
 existing='{"request_id":"old"}\n';
 context.receipts.old={status:'rejected',request_sha256:require('node:crypto').createHash('sha256').update(existing).digest('hex')};
 const client=createCandidateAnnotationClient(context,{fetch,crypto});await client.connect(token);
 putStatus=409;await assert.rejects(client.submit([{representative:'AC1',value:'A1'}]),/changed during/);
 const first=JSON.parse(Buffer.from(savedBody.content,'base64').toString());assert.equal(savedBody.sha,'b'.repeat(40));
 putStatus=201;await client.submit([{representative:'AC1',value:'A1'}]);
 assert.equal(JSON.parse(existing).request_id,first.request_id);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_uncertain_save_is_recovered_by_digest_without_second_write():
    assert run_node(PRELUDE + r"""
(async()=>{
 const client=createCandidateAnnotationClient(context,{fetch,crypto});await client.connect(token);timeout=true;
 const edits=[{representative:'AC1',value:'A1'}];
 await assert.rejects(client.submit(edits),/could not confirm/);
 await assert.rejects(client.submit([{representative:'AC1',value:'A2'}]),/previous save/);
 const result=await client.submit(edits);assert.equal(result.recovered,true);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_disconnect_cannot_restore_inflight_authentication():
    assert run_node(PRELUDE + r"""
(async()=>{
 let resolve;
 const waiting=new Promise(done=>resolve=done);
 const delayed=async(...args)=>{await waiting;return fetch(...args)};
 const client=createCandidateAnnotationClient(context,{fetch:delayed,crypto});
 const connect=client.connect(token);client.disconnect();resolve();
 await assert.rejects(connect,/disconnected/);
 await assert.rejects(client.submit([{representative:'AC1',value:'A1'}]),/Connect to GitHub/);
 assert.equal(calls.some(c=>c.init.method==='PUT'),false);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def annotation_record(candidate):
    record = copy.deepcopy(candidate)
    record["preview"]["input_kind"] = "candidate_sequences"
    record["candidate_publication"] = dict(status="current", state_sha256="a" * 64, generation=2, tree_generation=1, representatives=3, open_review=0)
    record["annotation_context"] = dict(schema="scanellome-candidate-annotation-context-v1", genus="Alphatorquevirus", state_sha256="a" * 64)
    return record


def test_editor_and_api_network_access_only_for_current_public_candidates(candidate):
    record = annotation_record(candidate)
    page = render_preview(record, public=True)
    assert 'id="annotationDialog"' in page
    assert "connect-src data: blob: https://api.github.com;" in page
    assert "function createCandidateAnnotationClient" in page
    assert "Click a representative star" in page
    local = render_preview(record)
    assert 'id="annotationDialog"' not in local
    assert "connect-src data: blob:;" in local
    assert "function createCandidateAnnotationClient" not in local
    record["annotation_context"]["state_sha256"] = "b" * 64
    stale = render_preview(record, public=True)
    assert 'id="annotationDialog"' not in stale
    assert "connect-src data: blob: https://api.github.com;" in stale


def test_missing_cluster_context_leaves_tree_readonly_and_explains_reason(candidate):
    record = annotation_record(candidate)
    del record["annotation_context"]
    record["annotation_error"] = "Incomplete cluster coverage <AC1>"
    page = render_preview(record, public=True)
    assert 'id="annotationDialog"' not in page
    assert 'Genotype editing unavailable: Incomplete cluster coverage &lt;AC1&gt;' in page


def test_credentials_do_not_use_storage_or_enter_viewer_payloads():
    source = (HERE / "annotation_client.js").read_text()
    assert "localStorage" not in source and "sessionStorage" not in source
    assert "pagehide" in source and "annotationToken" not in source
    hook = (HERE / "ui.html").read_text()
    assert "scanEditGenotype" in hook and "type:'scanellome-annotate'" in hook
    assert "annotationToken" not in hook and "Authorization" not in hook


def test_annotation_conflicts_are_visible_and_escaped(candidate):
    record = annotation_record(candidate)
    record["annotation_context"]["conflicts"] = {"AC1": {"reason": "Sequence changed <review>"}}
    page = render_preview(record, public=True)
    assert "1 genotype annotation(s) need review" in page
    assert "AC1: Sequence changed &lt;review&gt;" in page


def test_current_publication_allows_older_tree_snapshot(candidate):
    record = annotation_record(candidate)
    record["candidate_snapshot"] = dict(generation=1, state_sha256="b" * 64)
    page = render_preview(record, public=True)
    assert 'id="annotationDialog"' in page


def test_github_parse_errors_do_not_expose_response_contents():
    assert run_node(PRELUDE + r"""
(async()=>{
 const invalid=async()=>({ok:true,status:200,async json(){throw new SyntaxError('unexpected '+token)}});
 const client=createCandidateAnnotationClient(context,{fetch:invalid,crypto});
 await assert.rejects(client.connect(token),error=>!error.message.includes(token)&&error.message.includes('unreadable JSON'));
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
