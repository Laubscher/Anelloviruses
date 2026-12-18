"""A no-hit tip can only submit an explicit decision for its own ORF1."""

import pytest

from test_candidate_curation_ui import END, SETUP, run_node


NO_HIT = SETUP + r"""
 const review_id='e'.repeat(64);
 Object.assign(curation,{
   no_hits:{AC4:review_id},no_hit_groups:{A:'1',NA:'n/a'},
   no_hit_next:{A:['Hetorquevirus-hominid2'],NA:[]},
   no_hit_species:['Hetorquevirus-Hominid1'],no_hit_hosts:['Homo_sapiens']
 });
 const assign={action:'release',review_id,species:'A/Hetorquevirus-hominid2/Homo_sapiens'};
 const exclude={action:'exclude',review_id,species:''};
"""


@pytest.mark.parametrize("decision", ["exclude", "assign"])
def test_request_uses_the_canonical_review_id(decision):
    assert run_node(NO_HIT + f" const change={decision};" + r"""
 await client.submitCuration(change);
 const data=JSON.parse(existing);
 assert.deepEqual(data,{schema:'scanellome-candidate-curation-request-v1',request_id:data.request_id,
   expected_state_sha256:stateHash,genus:context.genus,...change});
 assert.equal(calls.filter(call=>call.init.method==='PUT').length,1);
""" + END)["passed"]


def test_no_hit_rejects_wrong_action_existing_species_missing_or_invalid_metadata():
    assert run_node(NO_HIT + r"""
 const invalid=[
   {...exclude,species:assign.species},{...exclude,action:'rescreen'},
   {...exclude,review_id:'f'.repeat(64)},{...assign,review_id:key},
   {action:'withdraw',accessions:['AC4']},{action:'restore',accessions:['AC4']}
 ];
 for(const species of ['', 'Hetorquevirus-hominid2', 'A/Hetorquevirus-hominid2',
   'A/Hetorquevirus-hominid2/', 'A/Hetorquevirus-hominid2/unknown',
   'A/Other-hominid2/Homo_sapiens', 'A/Hetorquevirus-hominid1/Homo_sapiens',
   'A/Hetorquevirus-hominid3/Homo_sapiens','NA/Hetorquevirus-hominid2/Homo_sapiens',
   '1/Hetorquevirus-hominid2/Homo_sapiens','A/Hetorquevirus-hominid2/Homo_sapiens/extra',
   ...['','0','abc-2','Xy2','a'.repeat(64)].map(s=>'A/Hetorquevirus-'+s+'/Homo_sapiens')]){
   invalid.push({...assign,species});
 }
 for(const change of invalid)await assert.rejects(client.submitCuration(change));
 delete curation.no_hits;
 await assert.rejects(client.submitCuration(exclude));
 await assert.rejects(client.submitCuration(assign));
 assert.ok(!calls.some(call=>call.init.method==='PUT'));
""" + END)["passed"]


def test_missing_or_outdated_numbering_only_blocks_assignment():
    assert run_node(NO_HIT + r"""
 const assigned='Hetorquevirus-hominid2';
 for(const row of [undefined,{}, {A:[]},{A:assigned},{A:['Hetorquevirus-hominid3']}]){
   curation.no_hit_next=row;
   await assert.rejects(client.submitCuration(assign));
   assert.deepEqual(curationSelection(curation,exclude),exclude);
 }
 curation.no_hit_next={A:[assigned]};
 curation.no_hit_species.push('Hetorquevirus-Hominid2');
 await assert.rejects(client.submitCuration(assign));
 delete curation.no_hit_species;
 await assert.rejects(client.submitCuration(assign));
 assert.ok(!calls.some(call=>call.init.method==='PUT'));
 await client.submitCuration(exclude);
 assert.equal(JSON.parse(existing).action,'exclude');
""" + END)["passed"]
