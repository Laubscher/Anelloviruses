from test_annotation_ui import run_node
from test_candidate_curation_ui import END, SETUP


CHECKS = SETUP + r"""
 const ids=Array.from({length:101},(_,i)=>i.toString(16).padStart(64,'0'));
 curation.rechecks=Object.fromEntries(ids.map((id,i)=>[id,'AC'+i]));
 const first={action:'recheck',review_ids:[ids[0]]};
 const batch={action:'recheck',review_ids:[ids[2],ids[1]]};
 curation.accept_reviews={[ids[4]]:{acc:'AC4'},[ids[5]]:{acc:'AC5',needs_host:true}};
 curation.edit_hosts=['Host_one','Host_two'];
 const accept={action:'accept_review',review_id:ids[4]};
 const withHost={action:'accept_review',review_id:ids[5],host:'Host_two'};
"""


def test_recheck_has_one_sorted_payload_and_recovers_after_a_timeout():
    assert run_node(CHECKS + r"""
 assert.deepEqual(curationSelection(curation,first),first);
 assert.equal(curationSelection(curation,{...batch,review_ids:ids.slice(0,100)}).review_ids.length,100);
 timeout=true;
 await assert.rejects(client.submitCuration(batch));
 const outcome=await client.submitCuration({...batch,review_ids:[ids[1],ids[2]]});
 assert.ok(outcome.recovered);
 assert.deepEqual(JSON.parse(existing),{schema:'scanellome-candidate-curation-request-v1',
   genus:context.genus,expected_state_sha256:stateHash,request_id:outcome.request_id,
   action:'recheck',review_ids:[ids[1],ids[2]]});
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
""" + END)["passed"]


def test_recheck_rejects_unverified_or_duplicate_records_and_mixed_actions():
    assert run_node(CHECKS + r"""
 curation.rechecks[ids[8]]=curation.rechecks[ids[9]];
 for(const review_ids of [ids,[],ids[1],null,[ids[1],ids[1]],[ids[8],ids[9]],['bad'],[key]]){
  await assert.rejects(client.submitCuration({...first,review_ids}));
 }
 for(const extra of [{species:''},{review_id:ids[2]},{host:'Host_one'},{note:'change'},
                     {sequence:'changed'},{accessions:['AC0']},{action:'exclude'}]){
  await assert.rejects(client.submitCuration({...first,...extra}));
 }
 liveState='{"generation":3}\n';
 await assert.rejects(client.submitCuration(first),/candidate has changed/i);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_validation_is_individual_and_only_adds_a_missing_verified_host():
    assert run_node(CHECKS + r"""
 assert.deepEqual(curationSelection(curation,accept),accept);
 assert.deepEqual(curationSelection(curation,withHost),withHost);
 for(const invalid of [{...accept,review_id:ids[1]},{...accept,review_ids:[ids[4]]},
   {...accept,host:'Host_one'},{...accept,sequence:'changed'},{...accept,species:''},
   {...withHost,host:'Unknown'},{...withHost,host:''},{...accept,review_id:ids[5]}]){
  await assert.rejects(client.submitCuration(invalid));
 }
 await client.submitCuration(withHost);
 const out=JSON.parse(existing);
 assert.deepEqual(out,{schema:'scanellome-candidate-curation-request-v1',genus:context.genus,
   expected_state_sha256:stateHash,request_id:out.request_id,...withHost});
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
""" + END)["passed"]
