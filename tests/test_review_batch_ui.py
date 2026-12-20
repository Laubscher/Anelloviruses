import json

from scanellome_db.candidate_pages import render_review
from scanellome_db.candidate_state import sha
from test_annotation_ui import run_node
from test_candidate_curation_ui import END, SETUP


def test_checkboxes_require_a_verified_non_representative(monkeypatch):
    keys = ["a" * 64, "b" * 64, "c" * 64]
    rows = {key: dict(accession=acc, status="open", reasons=["candidate_tree:orf1_frame"],
                      kinds=["orf1"], sequence_file="missing.fasta")
            for key, acc in zip(keys, ["AC1", "AC2", "AC3"])}
    snapshot = json.dumps(dict(representatives=["AC2"])).encode()
    bundle = dict(state=dict(generation=1, tree_snapshot_sha256=sha(snapshot)), state_sha256="f" * 64,
                  files={"review.json": json.dumps(dict(records=rows)).encode(), "tree_snapshot.json": snapshot})
    monkeypatch.setattr("scanellome_db.review_alignment.comparisons", lambda *_: {})
    monkeypatch.setattr("scanellome_db.review_removal.eligible_removals",
                        lambda *_: {keys[0]: "AC1", keys[1]: "AC2"})
    page = render_review("Alphatorquevirus", bundle)
    assert page.count('class="pick ui"') == 1
    assert 'aria-label="Select AC1 for exclusion"' in page
    assert 'data-rep="true"' in page
    assert page.count('class="remove ui"') == 2
    assert 'class="pick ui"' not in render_review("Alphatorquevirus", bundle | {"state_sha256": ""})


def test_review_selection_shares_a_single_request_and_recovers_after_timeout():
    assert run_node(SETUP + r"""
 const first='a'.repeat(64),second='b'.repeat(64),rep='c'.repeat(64);
 curation.batch_removals={[first]:'AC1',[second]:'AC2'};
 curation.review_removals={...curation.batch_removals,[rep]:'AC3'};
 const change={action:'exclude',species:'',review_ids:[second,first]};
 const single={action:'exclude',species:'',review_id:rep};
 assert.deepEqual(curationSelection(curation,single),single);
 for(const edit of [{action:'release'},{action:'withdraw',accessions:['AC1']},{species:'other'},
                    {review_id:first},{accessions:[]},{review_ids:[first,rep]},
                    {review_ids:[first]},{review_ids:[first,first]},{review_ids:[first,key]},
                    {review_ids:[]},{review_ids:null},{review_ids:'invalid'}]){
   await assert.rejects(client.submitCuration({...change,...edit}));
 }
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
 timeout=true;
 await assert.rejects(client.submitCuration(change));
 const outcome=await client.submitCuration({...change,review_ids:[first,second]});
 assert.ok(outcome.recovered);
 assert.deepEqual(JSON.parse(existing),{schema:'scanellome-candidate-curation-request-v1',
   genus:context.genus,expected_state_sha256:stateHash,request_id:outcome.request_id,
   action:'exclude',species:'',review_ids:[first,second]});
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
""" + END)["passed"]


def test_review_selection_limit_and_changed_generation():
    assert run_node(SETUP + r"""
 const ids=Array.from({length:101},(_,i)=>i.toString(16).padStart(64,'0'));
 curation.batch_removals=Object.fromEntries(ids.map((id,i)=>[id,'AC'+i]));
 curation.review_removals={...curation.batch_removals};
 const change={action:'exclude',species:'',review_ids:ids.slice(0,100)};
 assert.deepEqual(curationSelection(curation,change),change);
 await assert.rejects(client.submitCuration({...change,review_ids:ids}));
 liveState='{"generation":3}\n';
 await assert.rejects(client.submitCuration(change),/candidate has changed/i);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]
