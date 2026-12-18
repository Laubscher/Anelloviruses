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
