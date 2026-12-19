from test_group_ui import HERE, run_js


def test_multiple_tip_curates_only_the_selected_case_with_confirmation():
    script = (HERE / "curation_client.js").read_text()
    assert run_js(script + r"""
const assert=require('node:assert/strict');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/alphatorquevirus-whole.html'};
const nodes={},el=id=>nodes[id]??=element();
function element(){
 return {value:'',options:[],querySelectorAll:()=>[],querySelector:el,classList:{toggle(){}},showModal(){this.open=true},
         append(){},replaceChildren(...items){this.options=items;this.value=items[0]?.value||''},
         add(option){this.options.push(option)}};
}
const document={createDocumentFragment:element},Option=function(label,value){return {label,value}};
const listeners={},addEventListener=(type,fn)=>listeners[type]=fn;
const genus='Alphatorquevirus',one=genus+'-homin1',two=genus+'-homin1%2';
const first='a'.repeat(64),held='b'.repeat(64),other='c'.repeat(64);
const row={accession:'AC2',status:'signal',species:[one,two,'Other-species'],p:'0.001'};
const context={genus,state_sha256:'state',eligible:{AC3:['A','label']},withdrawn:[],cases:{
 [first]:{...row,accession:'AC1',status:'incomplete'},[held]:row}};
const record={name:genus,version:'2026.1',preview:{whole_tree:true,multiple_species_accessions:['AC1','AC2']},
 json:{tree:{children:[{name:'AC1'},{name:'AC2'},{name:'AC3'}]}},
 candidate_publication:{generation:4,status:'current',state_sha256:'state'},curation_context:context};
const reader={contentWindow:{}},saved=[];
mountCandidateCuration({el,reader,getName:()=>genus,getTicket:()=>2,publicPage:true,getRecord:()=>record},
 {sharedClient:()=>({account:()=>true,submitCuration:async change=>{saved.push(change);return {url:'mock'}}})});
const click=(accession,ticket=2)=>listeners.message({source:reader.contentWindow,
 data:{type:'scanellome-curate',name:genus,ticket,accession}});
const modal=el('curationDialog'),confirm=el('curationConfirm'),save=el('curationSave');
const pick=(id,value)=>{el(id).value=value;el(id).onchange()};
const approve=()=>{confirm.checked=true;confirm.onchange()};
click('AC2',1);
assert.ok(!modal.open);
context.cases[other]=row;click('AC2');delete context.cases[other];
assert.ok(!modal.open);
record.preview.multiple_species_accessions=['AC1'];click('AC2');
assert.ok(!modal.open);
record.preview.multiple_species_accessions.push('AC2');
click('AC1');assert.ok(el('multipleRelease').disabled);modal.open=false;
click('AC2');
assert.ok(modal.open&&el('curationCase').disabled&&el('curationBatch').hidden&&el('curationNoHit').hidden);
assert.equal(el('curationCase').value,held);
assert.equal(el('multipleAction').value,'');
assert.ok(confirm.disabled&&save.disabled);
assert.match(el('curationNote').textContent,/adjusted p = 0.001/);
assert.equal(el('multipleDetails').href,'./alphatorquevirus/review.html#AC2');
pick('multipleAction','exclude');approve();assert.ok(!save.disabled);
pick('multipleAction','rescreen');assert.ok(!confirm.checked&&save.disabled);
pick('multipleAction','release');assert.ok(confirm.disabled&&save.disabled);
assert.deepEqual(el('curationSpecies').options.map(o=>o.value),['',one,two]);
pick('curationSpecies','Other-species');assert.ok(confirm.disabled);
pick('curationSpecies',two);approve();
assert.ok(!save.disabled);
assert.equal(saved.length,0);
(async()=>{
 await save.onclick();
 assert.deepEqual(saved,[{action:'release',review_id:held,species:two}]);
 assert.ok(save.disabled);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
