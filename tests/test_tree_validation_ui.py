from test_annotation_ui import run_node
from test_candidate_curation_ui import END, SETUP


VALIDATIONS = SETUP + r"""
 const [ready,hosted,watch,remove,another]=['a','b','c','e','f'].map(letter=>letter.repeat(64));
 curation.accept_reviews={
  [ready]:{acc:'AC4'},
  [hosted]:{acc:'AC5',needs_host:true},
  [watch]:{acc:'AC1',monitored:true,attention:false}
 };
 curation.edit_hosts=['Host_one'];
 curation.review_removals={[remove]:'AC7',[another]:'AC4'};
 const validate={action:'accept_review',review_id:ready};
 const monitor={action:'accept_review',review_id:hosted,host:'Host_one',monitor:true};
 const exclude={action:'exclude',review_id:remove,species:''};
 const mixed={action:'review_batch',decisions:[exclude,validate,monitor]};
"""


def test_assignment_monitoring_uses_existing_eligibility_checks():
    assert run_node(VALIDATIONS + r"""
 const match={action:'release',review_id:key,species:'Hetorquevirus-hominid1',monitor:true};
 const id='0'.repeat(64),name='Hetorquevirus-hominid3';
 Object.assign(curation,{no_hits:{AC8:id},no_hit_groups:{NA:'n/a'},no_hit_hosts:['Host_one'],
                         no_hit_species:[],no_hit_next:{NA:[name]}});
 const novel={action:'release',review_id:id,species:'NA/'+name+'/Host_one',monitor:true};
 for(const selection of [match,novel,validate,monitor])assert.deepEqual(curationSelection(curation,selection),selection);
 for(const invalid of [
  {...novel,species:'NA/'+name+'/Wrong'}, {...match,species:'Other-test'}, {...match,review_ids:[key]},
  {...match,action:'exclude',species:''}, {...match,action:'rescreen',species:''}, {...match,monitor:false},
  {...monitor,monitor:'true'}, {...monitor,host:'Wrong'}, {...validate,monitor:1},
  {...exclude,monitor:true}, {action:'withdraw',accessions:['AC1'],monitor:true}
 ])await assert.rejects(client.submitCuration(invalid));
 curation.cases[key].status='incomplete';
 await assert.rejects(client.submitCuration(match),/incomplete/);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
 await client.submitCuration(novel);
 const saved=JSON.parse(existing);
 assert.equal(saved.action,'release');assert.equal(saved.species,novel.species);
 assert.equal(saved.monitor,true);
""" + END)["passed"]


def test_monitored_decision_requires_alert_to_request_monitoring_again():
    assert run_node(VALIDATIONS + r"""
 const keep={action:'accept_review',review_id:watch},renew={...keep,monitor:true};
 assert.deepEqual(curationSelection(curation,keep),keep);
 await assert.rejects(client.submitCuration(renew));
 curation.accept_reviews[watch].attention=true;
 assert.deepEqual(curationSelection(curation,renew),renew);
 await client.submitCuration(renew);
 const saved=JSON.parse(existing);
 assert.equal(saved.action,'accept_review');assert.equal(saved.monitor,true);
 assert.equal(saved.review_id,watch);
""" + END)["passed"]


def test_review_batch_preserves_order_and_representative_confirmation():
    assert run_node(VALIDATIONS + r"""
 assert.deepEqual(curationSelection(curation,mixed),mixed);
 const single={action:'review_batch',decisions:[validate]};
 assert.deepEqual(curationSelection(curation,single),single);
 assert.throws(()=>curationSelection(curation,{...mixed,confirm_representatives:[]}));
 curation.review_representatives={[remove]:'AC7',[hosted]:'AC5'};
 const checked={...mixed,confirm_representatives:['AC5','AC7']};
 assert.deepEqual(curationSelection(curation,checked),checked);
 for(const invalid of [mixed,{...checked,confirm_representatives:['AC7','AC5']},
                      {...checked,confirm_representatives:['AC5']},{...checked,confirm_representatives:['AC5','AC7','AC8']},
                      {...checked,decisions:[...mixed.decisions,validate]}]){
  await assert.rejects(client.submitCuration(invalid));
 }
 timeout=true;
 await assert.rejects(client.submitCuration(checked));
 const result=await client.submitCuration(checked);
 assert.ok(result.recovered);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 const saved=JSON.parse(existing);
 assert.deepEqual(saved.decisions,mixed.decisions);
 assert.deepEqual(saved.confirm_representatives,checked.confirm_representatives);
""" + END)["passed"]


def test_review_batch_rejects_unrelated_actions_and_ambiguous_accessions():
    assert run_node(VALIDATIONS + r"""
 const ids=Array.from({length:101},(_,i)=>i.toString(16).padStart(64,'0'));
 const decisions=ids.map((id,i)=>{
  curation.accept_reviews[id]={acc:'XY'+i};
  return {action:'accept_review',review_id:id};
 });
 const limit={action:'review_batch',decisions:decisions.slice(0,100)};
 assert.deepEqual(curationSelection(curation,limit),limit);
 for(const rows of [[],[null],null,'invalid',decisions,[validate,validate],[mixed],
   [validate,{...exclude,review_id:another}],[{...exclude,review_id:key}],
   [{...exclude,species:'Other'}],[{...exclude,host:'Host_one'}],[{...exclude,review_ids:[ready,hosted]}],
   [{action:'release',review_id:key,species:'Hetorquevirus-hominid1'}],
   [{action:'withdraw',accessions:['AC1']}],[{action:'recheck',review_ids:ids.slice(0,2)}]]){
  await assert.rejects(client.submitCuration({...mixed,decisions:rows}));
 }
 await assert.rejects(client.submitCuration({...mixed,accessions:['AC4']}));
 liveState='{"generation":4}\n';
 await assert.rejects(client.submitCuration(mixed),/candidate has changed/i);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,0);
""" + END)["passed"]


def test_tree_monitored_tip_reconfirm_on_switch_and_stop_on_stale_generation():
    from test_group_ui import HERE, run_js

    assert run_js((HERE / "curation_client.js").read_text() + r"""
const assert=require('node:assert/strict');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/betatorquevirus-whole.html'};
function element(){
 return {value:'',options:[],querySelectorAll:()=>[],querySelector:el,classList:{toggle(){}},showModal(){},
         append(){},replaceChildren(...items){this.options=items;this.value=items[0]?.value||''},
         add(option){this.options.push(option)}};
}
const nodes={},el=id=>nodes[id]??=element();
const document={createDocumentFragment:element,createElement:element},Option=function(label,value){return {label,value}};
function addEventListener(){}
const genus='Betatorquevirus',key='a'.repeat(64),other='b'.repeat(64);
const context={genus,state_sha256:'state',eligible:{AC1:['A','one'],AC2:['A','two']},withdrawn:[],cases:{},
 accept_reviews:{[key]:{acc:'AC1',monitored:true,attention:true},[other]:{acc:'AC2',monitored:true}}};
const record={name:genus,version:'2026.1',json:{tree:{children:[{name:'AC1'},{name:'AC2'}]}},
 candidate_publication:{generation:4,status:'current',state_sha256:'state'},curation_context:context};
const saved=[],dialog=mountCandidateCuration({el,publicPage:true,getRecord:()=>record},
 {sharedClient:()=>({account:()=>true,submitCuration:async change=>{saved.push(change);return {url:'mock'}}})});
const confirm=el('curationConfirm'),monitor=el('curationMonitor'),save=el('curationSave');
const pick=(id,value)=>{el(id).value=value;el(id).onchange()};
const approve=()=>{confirm.checked=true;confirm.onchange()};
dialog.open('AC1');
assert.equal(el('curationRecord').value,key);
assert.equal(save.textContent,'Validate');
assert.ok(!monitor.hidden&&monitor.disabled&&save.disabled);
approve();assert.ok(!monitor.disabled);
pick('curationRecord',other);
assert.ok(monitor.hidden&&save.disabled&&!confirm.checked);
pick('curationAction','withdraw');
assert.equal(el('curationAccessions').value,'AC2');
assert.equal(save.textContent,'Exclude');
assert.equal(el('curationApproval').textContent,'Confirm exclusion of AC2.');
dialog.open('AC1');approve();
(async()=>{
 record.candidate_publication.state_sha256='new';
 await monitor.onclick();
 assert.ok(!saved.length&&!confirm.checked);
 record.candidate_publication.state_sha256='state';
 approve();await monitor.onclick();
 assert.deepEqual(saved,[{action:'accept_review',review_id:key,monitor:true}]);
 assert.ok(save.disabled&&monitor.disabled);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
