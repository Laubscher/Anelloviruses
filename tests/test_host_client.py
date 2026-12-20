"""Per-accession host changes share the existing annotation batch."""
from test_annotation_ui import PRELUDE, run_node


SETUP = PRELUDE + r"""
context.hosts={AC1:'Homo_sapiens',AC2:'n/a'};
(async()=>{
"""
END = """
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
"""


def test_host_and_cluster_genotype_can_target_the_same_representative():
    assert run_node(SETUP + r"""
 const client=createCandidateAnnotationClient(context,{fetch,crypto});
 await client.connect(token);
 const edits=[{field:'HOST',accession:'AC2',value:'  Homo   sapiens '},
              {field:'HOST',accession:'AC1',value:''},{representative:'AC1',value:'A1'}];
 timeout=true;
 await assert.rejects(client.submit(edits),/could not confirm/);
 const result=await client.submit(edits.reverse());
 assert.ok(result.recovered);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,1);
 const data=JSON.parse(existing);
 assert.equal(data.base_state_sha256,stateHash);
 assert.deepEqual(data.edits,[{field:'GENOTYPE',representative:'AC1',value:'A1',cluster_sha256:'a'.repeat(64)},
                              {field:'HOST',accession:'AC1',value:'n/a'},
                              {field:'HOST',accession:'AC2',value:'Homo_sapiens'}]);
 assert.equal(existing.includes(token),false);
 assert.equal(savedBody.message,'Annotate Hetorquevirus genotypes and hosts');
""" + END)["passed"]


def test_host_validation_scope_and_stale_requests():
    assert run_node(SETUP + r"""
 const client=createCandidateAnnotationClient(context,{fetch,crypto});
 await client.connect(token);
 const change={field:'HOST',accession:'AC2',value:'Homo sapiens'};
 for(const value of [null,1,'Human,ID','\n','M\tN','<x>','x'.repeat(129),'+x','Homo=sapiens','é']){
  await assert.rejects(client.submit([{...change,value}]));
 }
 assert.equal(client.normalize('x'.repeat(128),'HOST').length,128);
 assert.equal(client.normalize('   ','HOST'),'n/a');
 assert.throws(()=>client.normalize('x'.repeat(65)));
 assert.throws(()=>client.normalize('A B'));
 for(const edits of [[change,change],[{...change,accession:'AC3'}],[{...change,accession:'__proto__'}],
    [{...change,field:'OTHER'}],[{...change,accession:undefined,representative:'AC1'}]]){
  await assert.rejects(client.submit(edits));
 }
 liveState='{"generation":3}\n';
 await assert.rejects(client.submit([change]),/candidate has changed/);
 assert.equal(calls.some(c=>c.init.method==='PUT'),false);
""" + END)["passed"]


def test_host_dialog_checks_source_and_tip_and_keeps_distinct_pending_changes():
    assert run_node(SETUP + r"""
 globalThis.location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/test.html'};
 globalThis.fetch=fetch;
 const events={},elements={},reader={contentWindow:{}};
 globalThis.addEventListener=(name,callback)=>{events[name]=callback};
 globalThis.document={createElement:()=>({
  style:{},children:[],append(...items){this.children.push(...items)},replaceChildren(...items){this.children=items},
  querySelectorAll(){return []},showModal(){this.open=true},close(){this.open=false}
 })};
 const el=id=>elements[id]??=document.createElement();
 context.hosts.AC3='n/a';
 context.host_conflicts={AC2:{reason:'Corrected sample'}};
 const tip={name:'AC2',node_attrs:{species:{value:'hominid4'},group:{value:'B'},genotype:{value:'B1'},
  ictv:{value:false},source_host:{value:'<sample>_host'}}};
 const record={candidate_publication:{status:'current',state_sha256:stateHash},annotation_context:context,
  json:{tree:{name:'AC3',children:[{name:'AC1',node_attrs:{representative:{value:'Representative'},source_host:{value:'Homo sapiens'}}},tip]}}};
 const options={el,reader,getRecord:()=>record,getName:()=>'demo',getTicket:()=>1,publicPage:true};
 const editor=mountCandidateAnnotations(options);
 const open=(accession,type='scanellome-edit-host',ticket=1,source=reader.contentWindow)=>
  events.message({source,data:{type,accession,ticket,name:'demo'}});
 open('AC3');open('AC2','scanellome-annotate');open('AC2','scanellome-edit-host',2);open('AC1','scanellome-edit-host',1,{});
 assert.ok(!el('annotationDialog').open);
 open('AC2');
 const info=()=>el('annotationCurrent').children[0].children.map(cell=>cell.textContent);
 assert.deepEqual(info(),['Species','hominid4 (ICTV=False)','Group','B','Genotype','B1',
  'Current host','NA','GenBank host','<sample> host']);
 assert.ok(el('annotationDialog').open);
 assert.ok(el('annotationDetails').hidden);
 assert.equal(el('annotationValue').maxLength,128);
 assert.equal(el('annotationValue').value,'n/a');
 assert.match(el('annotationConflict').textContent,/Corrected sample/);
 el('annotationValue').value='Homo sapiens';el('annotationAdd').onclick();
 el('annotationClose').onclick();open('AC1','scanellome-annotate');
 assert.equal(el('annotationCurrent').textContent,'Current genotypes: n/a');
 assert.equal(el('annotationValue').maxLength,64);
 assert.equal(el('annotationDetails').hidden,false);
 assert.equal(el('annotationMembers').children.length,2);
 el('annotationValue').value='A2';el('annotationAdd').onclick();
 el('annotationClose').onclick();open('AC1');
 assert.deepEqual(info(),['Species','NA','Group','NA','Genotype','Not assigned','Current host','Homo sapiens']);
 assert.equal(el('annotationMembers').children.length,0);
 assert.equal(el('annotationValue').value,'Homo_sapiens');
 el('annotationValue').value='';el('annotationAdd').onclick();
 assert.equal(el('annotationPending').children.length,3);
 el('annotationPending').children[2].children[1].onclick();
 el('annotationClose').onclick();open('AC2');
 assert.equal(el('annotationValue').value,'Homo_sapiens');
 await editor.sharedClient().connect(token);
 assert.ok(editor.sharedClient().account());
 assert.equal(elements.annotationToken,undefined);
 await el('annotationSave').onclick();
 assert.deepEqual(JSON.parse(existing).edits,[
   {field:'GENOTYPE',representative:'AC1',value:'A2',cluster_sha256:'a'.repeat(64)},
   {field:'HOST',accession:'AC2',value:'Homo_sapiens'}]);
 assert.equal(el('annotationPending').children.length,0);
 assert.ok(el('annotationAdd').disabled);
 events.pagehide();
 assert.equal(editor.sharedClient().account(),'');
""" + END)["passed"]
