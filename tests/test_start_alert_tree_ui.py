from test_group_ui import HERE, run_js
from test_annotation_ui import run_node
from test_candidate_curation_ui import END, SETUP


STARTS = SETUP + r"""
 const rows=Array.from({length:101},(_,n)=>({
  accession:'AC'+(n+1),start_nt:43,sequence_sha256:n.toString(16).padStart(64,'0')
 }));
 curation.start_choices=Object.fromEntries(rows.map(row=>[row.accession,{
  sequence_sha256:row.sequence_sha256,positions:[43,52]
 }]));
 const batch=revisions=>({action:'revise_start',revisions});
 const [one,two]=rows;
"""


def test_batch_start_revisions_use_one_request_and_keep_independent_positions():
    assert run_node(STARTS + r"""
 const proposal=batch([{...two,start_nt:52},one]);
 for(const change of [batch([one]),proposal,batch(rows.slice(0,100))]){
  assert.deepEqual(curationSelection(curation,change),change);
 }
 await client.submitCuration(proposal);
 const saved=JSON.parse(existing);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 assert.equal(saved.action,'revise_start');
 assert.deepEqual(saved.revisions,proposal.revisions);
 assert.equal(saved.expected_state_sha256,curation.state_sha256);
 assert.ok(!Object.hasOwn(saved,'accessions'));
""" + END)["passed"]


def test_start_batch_rejects_mixed_duplicate_unavailable_and_stale_revisions():
    assert run_node(STARTS + r"""
 curation.starts={AC1:[one.sequence_sha256,2040,'TAA']};
 const single={action:'revise_start',accessions:['AC1'],start_nt:43,sequence_sha256:one.sequence_sha256};
 assert.deepEqual(curationSelection(curation,single),single);
 for(const invalid of [batch(null),batch([]),batch(rows),batch([null]),batch([one,{...one,start_nt:52}]),
    batch([{...one,accession:'OTHER'}]),batch([one,{...two,sequence_sha256:one.sequence_sha256}]),
    batch([{...one,action:'withdraw'}]),{...single,revisions:[two]}, {...batch([two]),monitor:true},
    {action:'withdraw',accessions:['AC1'],revisions:[one]},
    ...[1,44,46,'43',null].map(start_nt=>batch([one,{...two,start_nt}]))]){
   await assert.rejects(client.submitCuration(invalid));
 }
 liveState='{"generation":4}\n';
 await assert.rejects(client.submitCuration(batch([one,two])),/candidate has changed/i);
 assert.ok(!calls.some(c=>c.init.method==='PUT'));
""" + END)["passed"]


def test_start_alert_picker_only_opens_eligible_tips_and_never_submits():
    script = (HERE / "curation_client.js").read_text()
    assert run_js(script + r"""
const assert=require('node:assert/strict');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/gammatorquevirus-whole.html'};
const nodes={},el=id=>nodes[id]??=element();
function element(){
 return {value:'',options:[],children:[],querySelectorAll:()=>[],querySelector:el,
         classList:{toggle(){}},showModal(){this.open=true},
         append(...items){this.children.push(...items)},add(o){this.options.push(o)},
         replaceChildren(...items){this.children=items;this.options=items}};
}
const document={createElement:element,createDocumentFragment:element};
const Option=function(label,value){return {label,value}};
function addEventListener(){}
const record={name:'Gammatorquevirus',version:'2026.1',preview:{whole_tree:true},
 json:{tree:{children:[{name:'AC1'},{name:'AC2'},{name:'AC3'}]}},
 candidate_publication:{generation:4,status:'current',state_sha256:'state',groups:[{group:'B',status:'current'}]},
 curation_context:{state_sha256:'state',withdrawn:[],cases:{},starts:{AC1:[],AC2:[],AC4:[]},
   eligible:{AC1:['B','homidi1'],AC2:['B','homidi1'],AC4:['A','homidi2']},
   start_alerts:{AC1:'ACG',AC3:'ACG',AC4:'ACG'},accept_reviews:{review:{acc:'AC1'}}}};
const editor=mountCandidateCuration({el,publicPage:true,getRecord:()=>record},
 {sharedClient:()=>({account:()=>true,submitCuration:()=>assert.fail()})});
const picker=el('startAlertPicker'),dialog=el('curationDialog');
editor.initStartAlerts('AC4');
assert.deepEqual(picker.options.map(o=>o.value),['','AC1']);
assert.ok(!dialog.open);
editor.initStartAlerts('AC1');
assert.ok(dialog.open&&el('curationConfirm').disabled&&el('curationSave').disabled);
assert.equal(el('curationAction').value,'revise_start');
assert.equal(el('startAccession').value,'AC1');
assert.match(el('startAdvisory').textContent,/ACG/);
assert.equal(el('startLoading').children[1].href,'gammatorquevirus-b.html?start_alert=AC1');
record.molecule='aa';
el('startAccession').onchange();
assert.equal(el('startLoading').children[1].href,'gammatorquevirus-b.html?start_alert=AC1&molecule=aa');
el('startAccession').value='AC2';el('startAccession').onchange();
assert.equal(el('startLoading').children[1].href,'gammatorquevirus-b.html?molecule=aa');
assert.ok(el('startAdvisory').hidden);
dialog.open=false;
picker.value='AC1';picker.onchange();
assert.ok(dialog.open&&!picker.value&&!el('startAdvisory').hidden);
dialog.open=false;
record.candidate_publication.state_sha256='newer';
picker.value='AC1';picker.onchange();
assert.ok(!dialog.open);
console.log(JSON.stringify({passed:true}));
""")["passed"]
