from test_annotation_ui import run_node
from test_candidate_curation_ui import END, SETUP
from test_review_alignment import GENUS, example
from scanellome_db.candidate_pages import render_review


def test_edit_only_when_original_is_verified(monkeypatch):
    bundle, (key, row) = example()
    page = render_review(GENUS, bundle)
    assert 'data-digest="' + row["sequence_sha256"] + '"' in page
    assert 'data-original="' in page and 'class="edit ui"' in page
    assert 'id="editOriginal" readonly' in page and 'id="agreeEdit" type="checkbox" disabled' in page
    assert key not in page.split("<script>")[1]
    monkeypatch.setattr("scanellome_db.review_edit.eligible_corrections", lambda *_: {})
    blocked = render_review(GENUS, bundle)
    assert 'class="remove ui"' in blocked and 'data-original=' not in blocked
    assert 'class="edit ui"' not in blocked
    bundle["files"][row["sequence_file"]] += b"A"
    assert 'data-remove=' not in render_review(GENUS, bundle)


EDIT = SETUP + r"""
 const sequence='ATG'+'CCC'.repeat(597)+'NCTTAA';
 const original=sequence.replace('N',''),digest='e'.repeat(64);
 curation.review_removals={[key]:'AC1'};
 curation.review_edits={[key]:{acc:'AC1',original,digest}};
 const edit={action:'correct_orf1',review_id:key,sequence_sha256:digest,sequence,note:'Verified archive'};
"""


def test_preview_requires_an_eligible_review_and_exact_input():
    assert run_node(EDIT + r"""
 assert.equal(readReviewSequence('>AC1.2 record\r\n'+sequence.toLowerCase(),'AC1'),sequence);
 assert.equal(readReviewSequence('>AC1,HOST=Test\n'+sequence,'AC1'),sequence);
 assert.equal(readReviewSequence(' ATG \nCCC ','AC1'),'ATGCCC');
 for(const raw of ['>AC2\nATG','>AC1\nATG\n>AC1\nCCC','ATG-CCC','>AC1\n','ATG*']){
   assert.throws(()=>readReviewSequence(raw,'AC1'));
 }
 const result=checkReviewEdit(curation,edit);
 assert.equal(result.ambiguity,1);
 assert.ok(result.aa.endsWith('X*'));
 assert.deepEqual(curationSelection(curation,edit),edit);
 for(const change of [{sequence_sha256:'d'.repeat(64)},{review_id:'1'.repeat(64)},{note:'  '},
   {note:'x'.repeat(301)},{note:'a\nb'},{review_ids:[key]},{species:''},{sequence:original}]){
   await assert.rejects(client.submitCuration({...edit,...change}));
 }
 for(const invalid of [sequence.toLowerCase(),sequence+'T','ATGTAG',sequence.slice(0,-3)+'CCC',
   'CTG'+sequence.slice(3),'ATGTAA'+sequence.slice(6),'ATGTAR'+sequence.slice(6),
   'ATGTAN'+sequence.slice(6),'ATG'+'NCT'.repeat(10)+sequence.slice(33),
   'ATG'+'CCC'.repeat(4000)+'TGA']){
   await assert.rejects(client.submitCuration({...edit,sequence:invalid}));
 }
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
 liveState='{"generation":3}\n';
 await assert.rejects(client.submitCuration(edit),/candidate has changed/i);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_correction_is_scoped_and_idempotent_on_retry():
    assert run_node(EDIT + r"""
 timeout=true;
 await assert.rejects(client.submitCuration(edit));
 const result=await client.submitCuration(edit);
 assert.ok(result.recovered);
 assert.deepEqual(JSON.parse(existing),{schema:'scanellome-candidate-curation-request-v1',
  genus:context.genus,expected_state_sha256:stateHash,request_id:result.request_id,...edit});
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
""" + END)["passed"]
