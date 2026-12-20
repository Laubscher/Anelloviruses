"""The shared candidate page stages species, monitoring and display-only choices."""

import json
from pathlib import Path

from scanellome_db.candidate_pages import render_review
from test_candidate_curation_ui import END, SETUP, run_node
from test_review_panel import held


ASSIGNMENTS = SETUP + r"""
 const second='e'.repeat(64), species='Hetorquevirus-hominid1';
 curation.cases[key].accession='AC4';
 curation.cases[second]={accession:'AC5',status:'no_signal',species:[species]};
 curation.ignorable=new Set(['AC7','AC4','AC8']);
 const first={action:'release',review_id:key,species,monitor:true};
 const plain={action:'release',review_id:second,species};
 const batch={action:'review_batch',decisions:[first,plain],ignore_accessions:['AC7','AC8']};
"""


def test_one_request_includes_species_and_per_record_tracking_and_ignores():
    assert run_node(ASSIGNMENTS + r"""
 const candidate={...batch,ignore_accessions:['AC8','AC7']};
 assert.deepEqual(curationSelection(curation,candidate),batch);
 timeout=true;
 await assert.rejects(client.submitCuration(candidate));
 const result=await client.submitCuration(batch);
 assert.ok(result.recovered);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 assert.deepEqual(JSON.parse(existing),{schema:'scanellome-candidate-curation-request-v1',
   request_id:result.request_id,expected_state_sha256:stateHash,genus:context.genus,...batch});
""" + END)["passed"]


def test_invalid_staged_changes_do_not_send_any_request():
    assert run_node(ASSIGNMENTS + r"""
 for(const skip of [[],['AC4'],['AC7','AC7'],['Unknown'],null,'AC7']){
   await assert.rejects(client.submitCuration({...batch,ignore_accessions:skip}));
 }
 for(const row of [first,{...plain,monitor:false},{...plain,species:'Unknown'},
     {...plain,action:'rescreen'},{...plain,host:'Not_allowed'}]){
   await assert.rejects(client.submitCuration({...batch,decisions:[first,row]}));
 }
 curation.cases[second].status='incomplete';
 await assert.rejects(client.submitCuration(batch));
 const skip=Array.from({length:99},(_,i)=>'AA'+i);
 curation.ignorable=new Set(skip);
 curation.cases[second].status='signal';
 assert.doesNotThrow(()=>curationSelection(curation,{...batch,ignore_accessions:skip.slice(1)}));
 await assert.rejects(client.submitCuration({...batch,ignore_accessions:skip}));
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_no_hit_batch_requires_different_verified_proposals():
    assert run_node(ASSIGNMENTS + r"""
 const a='0'.repeat(64),b='1'.repeat(64),name='Hetorquevirus-hominid3';
 Object.assign(curation,{no_hits:{AC10:a,AC11:b},no_hit_groups:{NA:'n/a'},no_hit_hosts:['Host_one'],
                         no_hit_species:[],no_hit_next:{NA:[name]}});
 const novel={action:'release',review_id:a,species:'NA/'+name+'/Host_one',monitor:true};
 const valid={...batch,decisions:[first,novel]};
 assert.deepEqual(curationSelection(curation,valid),valid);
 await assert.rejects(client.submitCuration({...batch,decisions:[novel,{...novel,review_id:b}]}));
 await assert.rejects(client.submitCuration({...batch,decisions:[{...novel,species:'NA/'+name+'/Other'}]}));
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_review_controls_and_reference_warning_are_unambiguous():
    raw = json.dumps({"records": {"a": held("AA100001", reasons=["reference_review=XY123456"])}}).encode()
    bundle = {"state": {"generation": 9, "target_version": "2026.1"}, "state_sha256": "a" * 64,
              "files": {"review.json": raw}}
    page = render_review("Betatorquevirus", bundle)
    for name in ("addAssignment", "addIgnore", "assignSelected", "ignoreSelected", "addApproval"):
        assert f'id="{name}"' in page
    assert "Species reference flagged - XY123456" in page
    assert "This warning concerns the reference sequence." in page
    assert 'id="recheckAll"' not in page and 'button("Recheck"' not in page and 'Request recheck' not in page


def test_ignoring_many_updates_just_the_shared_file_once():
    client = Path(__file__).parents[1] / "scanellome_db/visualization/review_ignored.js"
    assert run_node(client.read_text() + r"""
const assert=require('node:assert/strict'), crypto=require('node:crypto').webcrypto;
const genus='Betatorquevirus', version='2026.1', state=JSON.stringify({genus,target_version:version});
const digest=require('node:crypto').createHash('sha256').update(state).digest('hex');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/betatorquevirus/review.html'};
const path='.github/requests/review-ignored/'+genus+'/'+version+'.json';
const auth={credential:()=>'fake',account:()=>'curator'};
const response=data=>({status:200,ok:true,json:async()=>data});
let writes=0,saved={schema:'scanellome-ignored-reviews-v1',genus,target_version:version,ignored:['XX3']};
async function fetch(endpoint,opts){
 if(opts.method==='PUT'){
  writes++;
  assert(endpoint.endsWith('/'+path));
  const body=JSON.parse(opts.body);
  assert.equal(body.sha,'d'.repeat(40));
  saved=JSON.parse(Buffer.from(body.content,'base64').toString());
  return response({commit:{sha:'d'.repeat(40)},content:{path}});
 }
 const raw=endpoint.endsWith('state.json?ref=dev')?state:JSON.stringify(saved);
 return response({type:'file',encoding:'base64',sha:'d'.repeat(40),content:Buffer.from(raw).toString('base64')});
}
(async()=>{
 const client=createReviewIgnores({genus,version,digest,auth},{location,crypto,fetch});
 for(const bad of [[],['XX1','XX1'],['../a'],Array.from({length:101},(_,i)=>'X'+i)]){
  await assert.rejects(client.ignoreMany(bad));
 }
 await client.ignoreMany(['XX2','XX1']);
 assert.deepEqual(saved.ignored,['XX1','XX2','XX3']);
 await client.ignoreMany(['XX1','XX2']);
 assert.equal(writes,1);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
