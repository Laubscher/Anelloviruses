import json

from scanellome_db.candidate_pages import render_review
from test_candidate_curation_ui import END, run_node
from test_no_hit_action import NO_HIT
from test_review_edit_ui import EDIT
from test_review_panel import held


def test_review_decisions_are_distinct_from_bulk_qc_removal(monkeypatch):
    first, second = "a" * 64, "b" * 64
    records = {first: held("AC1"), second: held("AC2", reasons=["no_hit"])}
    bundle = dict(state=dict(generation=1), state_sha256="f" * 64,
                  files={"review.json": json.dumps(dict(records=records)).encode()})
    choices = dict(cases={first: dict(accession="AC1", status="no_signal",
                                      species=["Betatorquevirus-homini1"])}, no_hits={"AC2": second})
    monkeypatch.setattr("scanellome_db.candidate_pages._review_assignments", lambda *_: choices)
    page = render_review("Betatorquevirus", bundle, ["AC2"], ["AC1"])
    assert all(f'data-assignment="{key}"' in page for key in records)
    assert 'data-digest="' + bundle["state_sha256"] + '"' in page
    assert 'data-remove="' not in page and 'class="pick ui"' not in page
    assert 'id="assignmentView"' in page and 'id="alignmentAssignment"' in page
    assert 'id="alignmentEdit"' in page
    script = page.split("<script>")[1]
    assert "function curationSelection(" in script
    assert all(key not in script for key in records)


def test_assignment_controls_require_one_matching_open_case():
    assert run_node(NO_HIT + r"""
 const item=curation.cases[key];
 item.accession='AC5';
 assert.equal(reviewAssignment(curation,'AC5',key),'multiple_species');
 assert.deepEqual(matchingSpecies(curation,item),['Hetorquevirus-hominid1']);
 assert.equal(reviewAssignment(curation,'AC4',review_id),'no_hit');
 assert.equal(reviewAssignment(curation,'AC4',key),'');
 assert.equal(reviewAssignment(curation,'AC5',review_id),'');
 assert.equal(reviewAssignment(curation,'AC6',key),'');
 curation.no_hits.AC6=review_id;
 assert.equal(reviewAssignment(curation,'AC4',review_id),'');
 curation.no_hits.AC6=key;
 assert.equal(reviewAssignment(curation,'AC5',key),'');
 delete curation.no_hits.AC6;
 curation.cases['b'.repeat(64)]=item;
 assert.equal(reviewAssignment(curation,'AC5',key),'');
 curation.cases['b'.repeat(64)]={...item,accession:'AC4'};
 assert.equal(reviewAssignment(curation,'AC4',review_id),'');
 assert.equal(reviewAssignment(curation,'AC4','b'.repeat(64)),'');
 curation.review_removals={[key]:'AC5'};
 assert.equal(reviewAssignment(curation,'AC5',key),'');
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_matching_and_no_hit_edits_do_not_authorize_bulk_exclusion():
    assert run_node(EDIT + r"""
 curation.review_removals={};
 curation.review_edits[key].acc='AC5';
 assert.throws(()=>curationSelection(curation,edit));
 curation.cases[key].accession='AC5';
 assert.deepEqual(curationSelection(curation,edit),edit);
 delete curation.cases[key];
 curation.no_hits={AC5:key};
 assert.deepEqual(curationSelection(curation,edit),edit);
 assert.throws(()=>curationSelection(curation,{...edit,action:'exclude',review_ids:[key,'c'.repeat(64)]}));
 assert.throws(()=>curationSelection(curation,{...edit,species:'Hetorquevirus-hominid1'}));
 await client.submitCuration(edit);
 const saved=JSON.parse(existing);
 assert.equal(saved.action,'correct_orf1');
 assert.equal(saved.review_id,key);
 assert.equal(saved.species,undefined);
 assert.equal(saved.review_ids,undefined);
""" + END)["passed"]
