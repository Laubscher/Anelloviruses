"""Only candidate-proposed species numbers are offered for a no-hit tip."""

from test_group_ui import HERE, run_js


def test_no_hit_number_is_read_only_or_selected_from_the_group_series():
    markup = (HERE / "curation.html").read_text()
    assert '<select id="noHitSpecies"' in markup
    assert '<input id="noHitSpecies"' not in markup
    script = (HERE / "curation_client.js").read_text()
    assert run_js(script + r"""
const assert=require('node:assert/strict');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/alphatorquevirus-whole.html'};
const nodes={},el=id=>nodes[id]??=element();
function element(){
 return {value:'',options:[],querySelectorAll:()=>[],querySelector:el,classList:{toggle(){}},showModal(){},
         append(){},replaceChildren(...items){this.options=items;this.value=items[0]?.value||''},
         add(option){this.options.push(option)}};
}
const document={createDocumentFragment:element};
const Option=function(label,value){return {label,value}};
function addEventListener(){}
const genus='Alphatorquevirus',one=genus+'-homin4',two=genus+'-cerco7';
const context={genus,state_sha256:'state',eligible:{},withdrawn:[],cases:{},no_hits:{AC4:'e'.repeat(64)},
 no_hit_groups:{A:'1',B:'2',NA:'n/a'},no_hit_hosts:['Homo_sapiens'],no_hit_species:[],
 no_hit_next:{A:[one],B:[],NA:[one,two]}};
const record={name:genus,version:'2026.1',preview:{whole_tree:true},json:{tree:{name:'AC4'}},
 candidate_publication:{generation:4,status:'current',state_sha256:'state'},curation_context:context};
const editor=mountCandidateCuration({el,publicPage:true,getRecord:()=>record},
 {sharedClient:()=>({account:()=>true})});
const pick=(id,value)=>{el(id).value=value;el(id).onchange()};
const species=el('noHitSpecies'),confirm=el('curationConfirm'),save=el('curationSave');
editor.open('AC4');
pick('noHitAction','release');
assert.equal(el('noHitGroup').value,'');assert.equal(el('noHitHost').value,'');
assert.ok(el('noHitGroup').options.find(o=>o.value==='B').disabled);
pick('noHitGroup','A');
assert.ok(species.disabled);assert.equal(species.value,one);
assert.ok(confirm.disabled);assert.ok(save.disabled);
pick('noHitHost','Homo_sapiens');
assert.ok(!confirm.disabled);assert.ok(save.disabled);
confirm.checked=true;confirm.onchange();assert.ok(!save.disabled);
pick('noHitGroup','NA');
assert.ok(!species.disabled);assert.equal(species.value,'');
assert.deepEqual(species.options.map(o=>o.value),['',one,two]);
assert.ok(!confirm.checked);assert.ok(confirm.disabled);assert.ok(save.disabled);
pick('noHitSpecies',two);
assert.ok(el('curationApproval').textContent.includes(two));
assert.ok(el('curationApproval').textContent.includes('ICTV=False'));
assert.ok(!confirm.disabled);assert.ok(save.disabled);
for(const proposals of [undefined,{A:[],B:[],NA:[]}]){
 context.no_hit_next=proposals;
 editor.open('AC4');
 assert.ok(el('noHitRelease').disabled);
 assert.ok(!el('noHitUnavailable').hidden);assert.match(el('noHitUnavailable').textContent,/number/);
 pick('noHitAction','exclude');
 assert.ok(!confirm.disabled);assert.ok(save.disabled);
 confirm.checked=true;confirm.onchange();assert.ok(!save.disabled);
}
console.log(JSON.stringify({passed:true}));
""")["passed"]
