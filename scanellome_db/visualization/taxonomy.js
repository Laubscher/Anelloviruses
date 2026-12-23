'use strict';
const taxonomy = (() => {
 const encode = text => new TextEncoder().encode(text);
 const hash = async bytes => Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),
   c=>c.toString(16).padStart(2,'0')).join('');
 const decode = str=>Uint8Array.from(atob(str),c=>c.charCodeAt(0));
 const unzip = bytes=>new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
 const check = (ok,message='The published trees and alignment could not be verified.')=>{if(!ok)throw new Error(message)};
 const genotype = s=>typeof s==='string'&&(s==='n/a'||/^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,63}$/.test(s));
 const species = s=>typeof s==='string'&&/^[a-zA-Z0-9][a-zA-Z0-9_.%/-]{0,127}$/.test(s);
 const prop = (tree,name)=>tree.node_attrs?.[name]?.value;
 const getJSON = (page,id)=>{
  const start='<script type="application/json" id="'+id+'">';
  const at=page.indexOf(start),end=page.indexOf('<\/script>',at);
  check(at>=0&&end>at,'A paired public IQ-TREE is not available for this genus yet.');
  return JSON.parse(page.slice(at+start.length,end));
 };
 function layout(tree){
  const tips=[],byId=new Map(),byName=new Map();
  function visit(node,parent){
   check(Number.isFinite(node.node_attrs?.div));
   const row={node,parent,first:tips.length};
   if(node.name){
    check(typeof node.name==='string'&&!byName.has(node.name));
    byName.set(node.name,row);
   }
   if(node.children?.length){
    for(const child of node.children)visit(child,row);
   }else{
    const id=node.name;
    check(typeof id==='string'&&/^[A-Z][A-Z0-9_]*(?:\.\d+)?$/.test(id));
    tips.push(id);byId.set(id,row);
   }
   row.last=tips.length-1;
  }
  visit(tree,null);
  return {tips,byId,byName};
 }
 function descendants(view,name){
  const row=view.byName.get(name);
  return row?view.tips.slice(row.first,row.last+1):[];
 }
 // One rooted clade is an exact contiguous interval in the current leaf order.
 function clade(view,selected){
  if(!selected.size)return null;
  let first=Infinity,last=-1;
  for(const id of selected){
   const row=view.byId.get(id);
   if(!row)return null;
   first=Math.min(first,row.first);last=Math.max(last,row.first);
  }
  if(last-first+1!==selected.size)return null;
  let row=view.byId.get(view.tips[first]);
  while(row&&row.last<last)row=row.parent;
  return row?.first===first&&row.last===last?row:null;
 }
 async function read(url,binary=false){
  const response=await fetch(url,{cache:'no-store',credentials:'omit',redirect:'error'});
  check(response.ok,'No current file is available for this genus.');
  return binary?new Uint8Array(await response.arrayBuffer()):response.text();
 }
 async function paired(data,preview){
  const slug=data.genus.toLowerCase();
  const html=preview?null:await read('../phylogeny/'+slug+'.html');
  const record=preview?preview.record:getJSON(html,'payload').sets[slug];
  const alt=preview?preview.alternate:getJSON(html,'iq-aa');
  const iq=record?.iqtree;
  check(iq?.translation==='public'&&record.name===data.genus&&record.json.meta.scanellome.lifecycle==='public'&&
   (!iq.engine||iq.engine==='IQ-TREE')&&iq.models.nt==='GTR+F+G4'&&iq.models.aa==='LG+F+G4'&&
   iq.sh_alrt>0&&iq.ufboot>0&&/^20\d\d\.[1-9]\d*$/.test(record.version)&&/^[0-9a-f]{40}$/.test(record.revision),
   'A paired public IQ-TREE is not available for this genus yet.');
  check(record.aa_newick===alt.newick&&await hash(encode(record.newick.trim()))===iq.tree_sha256.nt&&
   await hash(encode(alt.newick.trim()))===iq.tree_sha256.aa);
  const nt=layout(record.json.tree),aa=layout(alt.tree);
  check(nt.tips.length===record.n&&aa.tips.length===record.n&&nt.tips.every(id=>aa.byId.has(id)));
  const file=record.fasta.codons;
  check(file.url==='data/'+slug+'/codons.bin?v='+file.sha256.slice(0,16));
  const raw=preview?decode(preview.codons):await read('../phylogeny/'+file.url,true);
  check(await hash(raw)===file.sha256);
  const fasta=await unzip(raw);
  check(await hash(encode(fasta))===iq.alignment_sha256.nt);
  const seen=new Set(),matched=new Set();
  await Promise.all(fasta.trim().split(/^>/m).filter(Boolean).map(async row=>{
   const [id,...lines]=row.trim().split(/\r?\n/);
   check(nt.byId.has(id)&&!seen.has(id));seen.add(id);
   const digest=await hash(encode(lines.join('').replaceAll('-','').toUpperCase()));
   if(data.tips[id]?.coding_sha256===digest&&data.tips[id].representative)matched.add(id);
  }));
  check(seen.size===record.n);
  const comparison=preview?preview.comparison:getJSON(html,'comparison-data')[slug];
  return {nt,aa,matched,record,specimens:data.specimens,credits:data.specimen_references,alternate:alt,comparisons:{nt:comparison,aa:alt.comparison},parts:preview?.parts};
 }
 async function mutationPart(pair,m,part){
  const ref=pair.comparisons[m]?.parts?.[part],slug=pair.record.name.toLowerCase();
  const stem=m==='aa'?'changes-aa-':'changes-';
  check(Number.isInteger(part)&&part>=0&&/^[a-f0-9]{64}$/.test(ref?.sha256)&&
   ref.url==='data/'+slug+'/'+stem+part+'.bin?v='+ref.sha256.slice(0,16));
  const raw=pair.parts?decode(pair.parts[ref.url]):await read('../phylogeny/'+ref.url,true);
  check(await hash(raw)===ref.sha256,'Mutation data do not match the public tree.');
  return JSON.parse(await unzip(raw));
 }
 function dataset(pair,m){
  const {record,alternate}=pair,aa=m==='aa',base=record.json;
  const dataset=structuredClone({...base,tree:aa?alternate.tree:base.tree}),meta=dataset.meta;
  meta.title+=' - IQ-TREE '+m.toUpperCase();
  if(aa)meta.description=alternate.description;
  meta.scanellome={...meta.scanellome,molecule:m,iqtree:record.iqtree};
  const short=value=>value?.startsWith(record.name+'_')?value.slice(record.name.length+1):value;
  const labels={true:'Recognized',false:'Not recognized'};
  const stack=[dataset.tree];
  let hasStatus=false,hasSample=false;
  while(stack.length){
   const node=stack.pop(),attrs=node.node_attrs;
   if(!node.children?.length){
    const extra=pair.matched?.has(node.name)&&pair.specimens?.[node.name];
    if(extra&&(!attrs.specimen_version||attrs.specimen_version.value===extra.specimen_version?.value)){
     for(const key of ['sample_type','specimen_version','isolation_source','tissue_type','biosample',
                       'bioproject','biosample_source','biosample_tissue','specimen_ref_ids']){
      if(extra[key])attrs[key]=extra[key];else delete attrs[key];
     }
     for(const id of (attrs.specimen_ref_ids?.value||'').split(' ')){
      if(/^[a-f0-9]{24}$/.test(id)&&pair.credits?.[id]){
       dataset.specimen_references??={};
       dataset.specimen_references[id]=pair.credits[id];
      }
     }
    }
    if(attrs.sample_type?.value)hasSample=true;
   }
   if(attrs.species)attrs.species.value=short(attrs.species.value);
   if(node.children?.length)stack.push(...node.children);
   else if(attrs.ictv){
    attrs.ictv.value=labels[String(attrs.ictv.value).toLowerCase()]||'Unknown';
    hasStatus=true;
   }
  }
  const species=meta.colorings.find(row=>row.key==='species');
  if(species?.scale)species.scale=species.scale.map(([name,color])=>[short(name),color]);
  if(hasStatus){
   meta.colorings=meta.colorings.filter(row=>row.key!=='ictv');
   meta.colorings.push({key:'ictv',type:'categorical',title:'ICTV status',
    scale:[['Recognized','#168678'],['Not recognized','#a77025'],['Unknown','#8495a2']]});
   meta.filters=[...new Set([...(meta.filters||[]),'ictv'])];
  }
  meta.colorings=meta.colorings.filter(row=>row.key!=='sample_type');
  meta.filters=(meta.filters||[]).filter(key=>key!=='sample_type');
  if(hasSample){
   meta.colorings.push({key:'sample_type',title:'Sample type',type:'categorical'});
   meta.filters.push('sample_type');
  }
  return dataset;
 }
 function batch(data,edits){
  const grouped=new Map();
  for(const [acc,edit] of edits){
   check(edit.from_species===edit.species,'Species changes require manual review. Save a proposal first.');
   const rep=data.tips[acc].representative;
   const cluster=data.context?.clusters[rep];
   check(cluster&&cluster.members.includes(acc),'The cluster is unavailable for editing.');
   if(grouped.has(rep))continue;
   for(const id of cluster.members){
    const tip=data.tips[id],other=edits.get(id);
    check(other?.genotype===edit.genotype&&tip?.representative===rep,
      'Include the entire candidate cluster of '+rep+' with one genotype, or save a proposal.');
    check(!tip.link||(tip.link.status==='ok'&&!tip.link.incomplete_panel),
      'Review uncertain links in the cluster of '+rep+' before changing its genotype. You can save a proposal.');
   }
   grouped.set(rep,{representative:rep,field:'GENOTYPE',value:edit.genotype});
  }
  return [...grouped.values()];
 }
 function status(tip,row){
  if(!tip)return 'Absent';
  if(tip.sequence_sha256!==row.sequence_sha256)return 'Sequence changed';
  if(tip.species===row.species&&tip.genotype===row.genotype)return 'Labels match';
  return tip.species===row.from_species&&tip.genotype===row.from_genotype?'Awaiting review':'Labels changed';
 }
 function proposal(data,pair,edits,id){
  const record=pair.record;
  check(edits.size&&edits.size<=5000,'Select 1 to 5000 changes.');
  for(const [acc,row] of edits){
   const tip=data.tips[acc];
   check(pair.matched.has(acc)&&row.accession===acc&&tip.sequence_sha256===row.sequence_sha256&&
     tip.species===row.from_species&&tip.genotype===row.from_genotype&&genotype(row.genotype)&&species(row.species)&&
     ['nt','aa'].includes(row.view)&&typeof row.note==='string'&&row.note.trim()&&row.note.length<=500,
     'Review these decisions against the current candidate.');
  }
  return {schema:'scanellome-taxonomy-proposal-v1',genus:data.genus,request_id:id,state_sha256:data.state_sha256,
   release:record.version,revision:record.revision,trees:record.iqtree.tree_sha256,edits:[...edits.values()]};
 }
 return {paired,descendants,mutationPart,dataset,clade,batch,status,proposal,layout,species,genotype,read,decode,unzip,prop};
})();
if(typeof document!=='undefined') (()=>{
 const $=id=>document.getElementById(id),put=(id,text)=>$(id).textContent=text;
 const config=JSON.parse($('config').textContent),offline=!!config.preview;
 const auth=offline?null:mountGitHubAuth({el:$,publicPage:true});
 $('offline').hidden=!offline;
 const genera=offline?Object.keys(config.preview):config.genera;
 for(const genus of genera)$('genus').add(new Option(genus,genus));
 const slugParam=new URLSearchParams(location.search).get('genus');
 $('genus').value=genera.find(g=>g.toLowerCase()===slugParam?.toLowerCase())||
   (genera.includes('Hetorquevirus')?'Hetorquevirus':genera[0]);
 const readers=new Map();
 let readerSource,serial=0,picking=true;
 let data,pair,mode,selected,edits,key,requestId,links,filtered,page,client,epoch=0,busy=false;
 const view=()=>pair[mode],basename=()=>data.genus+'-'+data.target_version;
 const short=s=>s?.startsWith(data.genus+'_')?s.slice(data.genus.length+1):s;
 const feedback=message=>put('feedback',message);
 function tab(name){
  for(const t of ['tree','links','draft']){
   $(t+'Tab').setAttribute('aria-pressed',t===name);
   $(t+'Panel').hidden=t!==name;
  }
  if(name==='tree')showReader();
  if(name==='draft')decisions();
  if(name==='links')renderLinks();
 }
 for(const t of ['tree','links','draft'])$(t+'Tab').onclick=()=>tab(t);
 function remember(){
  requestId=crypto.randomUUID();
  try{
   if(edits.size)localStorage.setItem(key,JSON.stringify(taxonomy.proposal(data,pair,edits,requestId)));
   else localStorage.removeItem(key);
   put('storage','Draft stored in this browser for this candidate and tree pair. Export a copy before the next update.');
  }catch{put('storage','This draft is held in memory only. Export it before leaving.')}
  put('count','('+edits.size+')');
 }
 function restore(){
  const r=pair.record;
  key=['scanellome-taxonomy',data.genus,data.state_sha256,r.revision,r.iqtree.tree_sha256.nt,r.iqtree.tree_sha256.aa].join('/');
  put('storage','Decisions stay local until explicitly saved. Export a copy before the next update.');
  try{
   const value=JSON.parse(localStorage.getItem(key));
   if(!value)return;
   const rows=new Map(value.edits.map(row=>[row.accession,row]));
   taxonomy.proposal(data,pair,rows,value.request_id);
   edits=rows;requestId=value.request_id;put('count','('+edits.size+')');
   feedback('Restored '+edits.size+' local decisions.');
  }catch{put('storage','Local storage is unavailable or an old draft could not be restored. Export your decisions.')}
 }
 async function load(){
  const job=++epoch,genus=$('genus').value,preview=config.preview?.[genus];
  for(const item of readers.values())dispose(item);
  data=pair=client=null;mode='nt';edits=new Map();selected=new Set();feedback('');
  for(const t of ['tree','links','draft']){$(t+'Panel').hidden=true;$(t+'Tab').disabled=true;$(t+'Tab').setAttribute('aria-pressed',false)}
  $('members').open=false;$('edit').reset();$('query').value=$('search').value='';
  for(const id of ['notice','version','linkCount','storage'])put(id,'');
  put('count','(0)');put('source','Loading '+genus+'...');
  try{
   const result=offline?JSON.parse(await taxonomy.unzip(taxonomy.decode(preview.data))):
     JSON.parse(await taxonomy.read('taxonomy/'+genus.toLowerCase()+'.json'));
   if(job!==epoch)return;
   if(result.schema!=='scanellome-taxonomy-v1'||result.genus!==genus)throw new Error('Candidate data mismatch.');
   data=result;
   put('version','Candidate '+data.target_version+' / Generation '+data.generation);
   put('source',Object.keys(data.tips).length.toLocaleString('en')+' candidate records. Checking the public IQ-TREE pair...');
   initLinks();
   $('linksTab').disabled=$('draftTab').disabled=false;
   if(auth&&data.context){
    if(data.context.genus!==data.genus||data.state_sha256!==data.context.state_sha256)throw new Error('Candidate annotation context mismatch.');
    client=createCandidateAnnotationClient(data.context,{auth});
   }
   const found=await taxonomy.paired(data,preview);
   if(job!==epoch)return;
   pair=found;
   const r=pair.record;
   put('source','Public '+r.version+' / '+r.revision.slice(0,8)+'    |    '+r.n+' tips    |    '+pair.matched.size+
    ' matched by accession and ORF1    |    '+Object.keys(data.tips).filter(id=>!pair.nt.byId.has(id)).length+' candidate records outside this tree');
   $('treeTab').disabled=false;
   $('speciesList').replaceChildren(...[...new Set(Object.values(data.tips).map(x=>x.species))].sort().map(s=>new Option(s,s)));
   restore();tab('tree');changeTree('nt');
  }catch(error){
   if(job!==epoch)return;
   put('source',data?Object.keys(data.tips).length.toLocaleString('en')+' candidate records':'Candidate snapshot unavailable.');
   put('notice',error.message+(data?' Tree editing is unavailable. You can review representative links and saved proposals.':''));
   if(data)tab('links');
  }
 }
 $('genus').onchange=load;
 function support(m){
  const split=taxonomy.clade(pair[m],selected);
  if(!split)return 'No matching rooted clade';
  if(!split.parent)return 'Whole tree';
  return ['sh_alrt','ufboot'].map(k=>taxonomy.prop(split.node,k)??'–').join(' / ');
 }
 function selection(){
  const ids=[...selected],ok=ids.filter(id=>pair.matched.has(id)),first=ids[0],tip=data.tips[first];
  $('stage').disabled=busy||!ok.length||ok.length!==ids.length;
  const cluster=data.context?.clusters[tip?.representative];
  $('cluster').hidden=ids.length!==1;
  $('cluster').disabled=ids.length!==1||!cluster||!cluster.members.every(x=>pair.matched.has(x));
  $('cluster').title=cluster?'All '+cluster.members.length+' members must match the public copy.':'Select a matched tip.';
  put('selection',ids.length===1?first:ids.length?ids.length+' tips selected':'Choose a tip or branch');
  let info='Review the same accessions on the NT and AA trees.';
  if(ids.length===1){
   const node=pair.nt.byId.get(first).node,prop=taxonomy.prop;
   info='Public '+(prop(node,'species')||'–')+' / '+(prop(node,'genotype')||'–')+
     (tip?'   |   Candidate '+short(tip.species)+' / '+tip.genotype:'   |   Absent from candidates');
   if(tip?.link)info+='   |   Rep. '+tip.representative+' ('+(tip.link.identity_pct?.toFixed(2)??'unmeasured')+(tip.link.identity_pct==null?'':'%')+')';
   if(edits.has(first))info+='   |   Draft '+short(edits.get(first).species)+' / '+edits.get(first).genotype;
  }else if(ids.length)info=ok.length+' matched across '+new Set(ok.map(id=>data.tips[id].species)).size+' candidate species.';
  if(ids.length!==ok.length)info+=' Read-only tips are absent, ineligible or have a different ORF1. Select only matched tips to edit.';
  put('detail',info);
  put('support',ids.length>1?'Rooted clade   SH-aLRT / UFBoot\nNT    '+support('nt')+'\nAA    '+support('aa'):
   'Select a clade to compare SH-aLRT and UFBoot support on both trees.');
  $('reset').disabled=!ids.length;
  $('members').hidden=ids.length<2;
  if(ids.length<2)$('members').open=false;
  listMembers();
  put('hiddenTips','');
  readers.get(mode)?.refresh?.();
 }
 function listMembers(){
  const rows=$('accessions');
  rows.replaceChildren();
  if(!$('members').open)return;
  for(const id of selected){
   const tip=data.tips[id],row=document.createElement('div');
   row.className='row between';
   const label=document.createElement('span');
   label.textContent=id+(pair.matched.has(id)?'   '+short(tip.species)+' / '+tip.genotype:'   Read only');
   const remove=button('×',()=>choose([id],true));
   remove.setAttribute('aria-label','Deselect '+id);
   row.append(label,remove);rows.append(row);
  }
 }
 $('members').ontoggle=listMembers;
 function choose(ids,combine=false){
  if(!combine)selected.clear();
  for(const id of ids){if(combine&&selected.has(id))selected.delete(id);else selected.add(id)}
  $('edit').reset();feedback('');selection();
 }
 function locate(id){
  if(!pair?.nt.byId.has(id))return;
  tab('tree');choose([id]);
 }
 function changeTree(m){
  mode=m;
  for(const k of ['nt','aa'])$(k).setAttribute('aria-pressed',k===m);
  const iq=pair.record.iqtree;
  put('model','IQ-TREE '+iq.version+'    |    '+iq.models[m]+'    |    SH-aLRT '+iq.sh_alrt+'    |    UFBoot '+iq.ufboot+
    '    |    Public branch lengths and rooting');
  if(!readers.has(m))openReader(m);
  showReader();selection();
 }
 for(const m of ['nt','aa'])$(m).onclick=()=>changeTree(m);
 $('reset').onclick=()=>choose([]);
 $('cluster').onclick=()=>choose(data.context.clusters[data.tips[[...selected][0]].representative].members);
 $('find').onclick=()=>{
  const term=$('query').value.trim().toLowerCase(),ids=view().tips;
  const start=ids.indexOf([...selected].at(-1))+1;
  const id=ids.slice(start).concat(ids.slice(0,start)).find(key=>[key,data.tips[key]?.species,
   taxonomy.prop(pair.nt.byId.get(key).node,'species')].join(' ').toLowerCase().includes(term));
  if(id)locate(id);else feedback('No matching tip in this public tree.');
 };
 $('query').onkeydown=e=>{if(e.key==='Enter')$('find').click()};
 // Keep each topology's zoom and filters local to its own Auspice instance.
 function setPicking(value){
  picking=value;
  $('pick').setAttribute('aria-pressed',value);
  $('explore').setAttribute('aria-pressed',!value);
  put('hint',value?'Click a tip or a full clade. Shift-click to combine. Explore for zoom and mutations.':
    'Click a branch to zoom. Click a tip or Shift-click a branch for mutations and selection.');
 }
 $('pick').onclick=()=>setPicking(true);
 $('explore').onclick=()=>setPicking(false);
 setPicking(true);
 const currentReader=item=>readers.get(item.m)===item;
 function dispose(item){
  readers.delete(item.m);
  item.observer?.disconnect();
  clearTimeout(item.timer);
  item.frame.remove();
 }
 function showReader(){
  const item=readers.get(mode);
  for(const other of readers.values())other.frame.inert=other!==item||!other.ready;
  $('opening').hidden=!!item?.ready;
  put('opening',item?.error||'Opening Auspice...');
  $('credits').disabled=!item?.ready;
  if(item?.refresh){
   item.frame.contentWindow.dispatchEvent(new Event('resize'));
   item.refresh();
  }
 }
 $('resetTree').onclick=()=>{
  dispose(readers.get(mode));
  changeTree(mode);
 };
 $('credits').onclick=()=>{
  put('terms',readers.get(mode).frame.contentDocument.getElementById('auspice-licenses').textContent);
  $('notices').showModal();
 };
 $('closeNotices').onclick=()=>$('notices').close();
 async function openReader(m){
  const frame=document.createElement('iframe'),ticket=++serial;
  const item={m,frame,ticket};
  readers.set(m,item);
  frame.title=data.genus+' IQ-TREE '+m.toUpperCase()+' in Auspice';
  frame.id='reader-'+m;frame.inert=true;
  const fail=()=>{
   if(!currentReader(item)||item.ready)return;
   item.error='Auspice could not open this tree. Use Reset view to retry.';
   if(m===mode)showReader();
  };
  try{
   readerSource??=taxonomy.unzip(taxonomy.decode(config.reader));
   const table=pair.comparisons[m];
   const [base,changes]=await Promise.all([readerSource,typeof table==='string'?
    taxonomy.unzip(taxonomy.decode(table)):JSON.stringify({root:table?.root,columns:table?.columns,summary:table?.summary})]);
   if(!currentReader(item))return;
   const content={
    'auspice-dataset':JSON.stringify(taxonomy.dataset(pair,m)),
    'scan-navigation':JSON.stringify({ticket,query:'?lang=en',exemplars:pair.record.exemplars}),
    'scan-comparisons':changes
   };
   frame.addEventListener('load',()=>{
    if(!currentReader(item)||item.ready||!frame.contentDocument?.getElementById('auspice-dataset'))return;
    attach(item);
   });
   frame.srcdoc=base.replace(/(id="(auspice-dataset|scan-navigation|scan-comparisons)">)[^<]*/g,
    (_,start,key)=>start+content[key].replaceAll('<','\\u003c'));
   $('viewport').append(frame);
   item.timer=setTimeout(fail,30000);
  }catch{fail()}
 }
 window.scanLoadChanges=async(ticket,name)=>{
  const item=[...readers.values()].find(r=>r.ticket===ticket);
  if(!item||!pair[item.m].byName.has(name))throw new Error('Expired tree.');
  const part=pair.comparisons[item.m]?.summary?.[name]?.[0];
  if(!item.chunk||item.chunk.index!==part){
   item.chunk={index:part,load:taxonomy.mutationPart(pair,item.m,part)};
  }
  const cached=item.chunk;
  let chunk;
  try{chunk=await cached.load}catch(error){if(item.chunk===cached)item.chunk=null;throw error}
  if(!currentReader(item)||!Array.isArray(chunk.nodes?.[name]))throw new Error('Reopen this branch in the current tree.');
  return {row:chunk.nodes[name],gaps:chunk.gaps?.[name]};
 };
 function attach(item){
  const win=item.frame.contentWindow,doc=win.document;
  const hover=win.scanHover,details=win.scanChanges;
  win.scanHover=(React,node)=>{
   const changes=hover(React,node),sh=taxonomy.prop(node,'sh_alrt'),uf=taxonomy.prop(node,'ufboot');
   if(!Number.isFinite(sh)||!Number.isFinite(uf))return changes;
   return React.createElement(React.Fragment,null,React.createElement('div',{className:'scan-hover'},
    'SH-aLRT '+sh+'% - UFBoot '+uf+'%'),changes);
  };
  win.scanChanges=(React,node)=>{
   const panel=details(React,node);
   if(!currentReader(item)||!pair[item.m].byName.has(node.name))return panel;
   const select=e=>{
    if(!currentReader(item)||item.m!==mode)return;
    e.currentTarget.closest('.panel').parentElement.click();
    choose(taxonomy.descendants(view(),node.name),e.shiftKey);
   };
   return React.cloneElement(panel,{},React.createElement('button',{type:'button',className:'scan-edit-genotype',
    onClick:select,title:'Shift-click to combine with your selection'},'Select for curation'),...panel.props.children);
  };
  doc.addEventListener('click',e=>{
   if(!picking||!currentReader(item)||item.m!==mode)return;
   const mark=e.target.closest('#MainTree .tip, #MainTree .branch');
   if(!mark)return;
   const ids=taxonomy.descendants(view(),mark.dataset.accession||mark.__data__?.n?.name);
   if(!ids.length)return;
   e.preventDefault();e.stopImmediatePropagation();choose(ids,e.shiftKey);
  },true);
  const style=doc.createElement('style');
  style.textContent='.tip[data-readonly]{filter:grayscale(1)}.curation-rings{pointer-events:none;fill:none;stroke-width:2}';
  doc.head.append(style);
  let queued=false;
  item.refresh=()=>{
   if(queued||!currentReader(item)||item.m!==mode||$('treePanel').hidden)return;
   queued=true;
   requestAnimationFrame(()=>{
    queued=false;
    if(!currentReader(item)||item.m!==mode||$('treePanel').hidden)return;
    const layer=doc.querySelector('#MainTree #tips');
    if(!layer?.querySelector('.tip[data-accession]'))return;
    if(!item.ready){
     clearTimeout(item.timer);item.ready=true;item.frame.inert=false;
     $('opening').hidden=true;$('credits').disabled=false;
    }
    highlight(doc,layer);
   });
  };
  item.observer=new MutationObserver(changes=>{
   if(changes.some(c=>c.type==='childList'?!c.target.closest?.('.curation-rings'):
     c.target.matches?.('#MainTree .tip')))item.refresh();
  });
  item.observer.observe(doc.body,{childList:true,subtree:true,attributes:true,
   attributeFilter:['cx','cy','r','visibility','style','transform']});
  item.refresh();
 }
 function highlight(doc,layer){
  const svg=name=>doc.createElementNS('http://www.w3.org/2000/svg',name);
  let rings=layer.querySelector('.curation-rings');
  if(!rings){
   rings=svg('g');rings.setAttribute('class','curation-rings');rings.setAttribute('aria-hidden','true');
   layer.appendChild(rings);
   for(const tip of layer.querySelectorAll('.tip'))tip.toggleAttribute('data-readonly',!pair.matched.has(tip.dataset.accession));
  }
  if(!edits.size&&!selected.size){
   if(rings.childElementCount)rings.replaceChildren();
   return;
  }
  let shown=0;
  const marks=[];
  for(const tip of layer.querySelectorAll('.tip[data-accession]')){
   const id=tip.dataset.accession,chosen=selected.has(id),draft=edits.has(id);
   if(!chosen&&!draft)continue;
   const radius=Number(tip.getAttribute('r'));
   if(!radius||tip.style.display==='none'||(tip.style.visibility||tip.getAttribute('visibility'))==='hidden'||
      tip.__data__?.inView===false||tip.__data__?.visibility===0)continue;
   if(chosen)shown++;
   const size=Math.max(7,radius*(tip.classList.contains('star-rep')?1.9:1)+3);
   const ring=(r,color)=>{
    const mark=svg('circle');
    for(const key of ['cx','cy'])mark.setAttribute(key,tip.getAttribute(key));
    mark.setAttribute('data-accession',id);mark.setAttribute('r',r);mark.setAttribute('stroke',color);
    marks.push(mark);
   };
   if(draft)ring(size,'#d87816');
   if(chosen)ring(size+(draft?3:0),'#007f87');
  }
  if(marks.length||rings.childElementCount)rings.replaceChildren(...marks);
  const hidden=selected.size-shown;
  const warning=hidden>0?hidden+' of '+selected.size+' selected outside this view. Decisions include them. Use Reset view to see all tips.':'';
  if($('hiddenTips').textContent!==warning)put('hiddenTips',warning);
 }
 function download(name,content,type){
  const a=document.createElement('a');a.download=basename()+'-'+name;
  a.href=URL.createObjectURL(new Blob([content],{type}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
 }
 function tsv(name,rows){
  const field=v=>String(v??'').replace(/[\t\r\n]+/g,' ').replace(/^(\s*[+=@-])/,"'$1");
  download(name+'.tsv',rows.map(r=>r.map(field).join('\t')).join('\n')+'\n','text/tab-separated-values;charset=utf-8');
 }
 function button(text,fn){
  const b=document.createElement('button');b.textContent=text;b.onclick=fn;return b;
 }
 function addRow(body,values){
  const row=$(body).insertRow();
  return values.map(v=>{const td=row.insertCell();if(v instanceof Node)td.append(v);else td.textContent=v;return td});
 }
 const tipButton=id=>pair?.nt.byId.has(id)?button(id,()=>locate(id)):id;
 function initLinks(){
  links=Object.entries(data.tips).filter(([,t])=>t.link).sort((a,b)=>
    (a[1].link.identity_pct??101)-(b[1].link.identity_pct??101)||a[0].localeCompare(b[0]));
  put('linkCount','('+links.length.toLocaleString('en')+')');
  const options=[['all','All links',links.length],['below_90','Below 90%'],['inherited_low','Below 90% with inherited genotype'],
    ['unmeasured','No measurement'],['incomplete_panel','Incomplete comparison panel']];
  $('filter').replaceChildren(...options.map(([k,name,n])=>new Option(name+' ('+(n??data.summary[k]??0)+')',k)));
  $('filter').value=data.summary.below_90?'below_90':'all';filterLinks();
 }
 function filterLinks(){
  page=0;
  const term=$('search').value.trim().toLowerCase(),f=$('filter').value;
  filtered=links.filter(([id,t])=>
   (f==='all'||t.link.status===f||(f==='incomplete_panel'&&t.link.incomplete_panel)||
    (f==='inherited_low'&&t.link.status==='below_90'&&t.link.inherited))&&
   [id,t.representative,t.species,t.genotype].join(' ').toLowerCase().includes(term));
  renderLinks();
 }
 function renderLinks(){
  $('links').replaceChildren();
  for(const [id,t] of filtered.slice(page,page+100)){
   const link=t.link,pct=link.identity_pct;
   const cells=addRow('links',[tipButton(id),tipButton(t.representative),pct==null?'Unknown':pct.toFixed(2)+'%',
    short(t.species),t.genotype,link.inherited||'–',link.incomplete_panel?'Incomplete':'–']);
   if(link.status==='below_90')cells[2].className='warning';
  }
  put('result',filtered.length?(page+1)+'–'+Math.min(filtered.length,page+100)+' of '+filtered.length+' links':'No matching links.');
  $('prev').disabled=page===0;$('next').disabled=page+100>=filtered.length;$('downloadLinks').disabled=!filtered.length;
 }
 $('filter').onchange=$('search').oninput=filterLinks;
 $('prev').onclick=()=>{page-=100;renderLinks()};$('next').onclick=()=>{page+=100;renderLinks()};
 $('downloadLinks').onclick=()=>tsv('links',[['genus','candidate','generation','member','representative','identity_pct','status','species','genotype','inherited','incomplete_panel'],
  ...filtered.map(([id,t])=>[data.genus,data.target_version,data.generation,id,t.representative,t.link.identity_pct,t.link.status,t.species,t.genotype,t.link.inherited,t.link.incomplete_panel])]);
 $('edit').onsubmit=e=>{
  e.preventDefault();
  if(busy||$('stage').disabled)return;
  let sp=$('species').value.trim();
  const gt=$('genotype').value.trim(),note=$('note').value.trim();
  if(!note||(!gt&&!sp))return feedback('Enter a species or genotype and a reason.');
  if(sp&&!sp.startsWith(data.genus+'_')&&!sp.startsWith('Unclassified-')){
   if(sp.includes('_'))return feedback('Choose a species in this genus.');
   sp=data.genus+'_'+sp;
  }
  if((gt&&!taxonomy.genotype(gt))||(sp&&!taxonomy.species(sp)))return feedback('Check the species and genotype formats.');
  const next=new Map(edits);
  for(const id of selected){
   if(!pair.matched.has(id))return feedback('The selection contains read-only tips.');
   const tip=data.tips[id],old=next.get(id);
   const row={accession:id,sequence_sha256:tip.sequence_sha256,from_species:tip.species,from_genotype:tip.genotype,
    species:sp||old?.species||tip.species,genotype:gt||old?.genotype||tip.genotype,view:mode,note};
   if(row.species===tip.species&&row.genotype===tip.genotype)next.delete(id);else next.set(id,row);
  }
  if(next.size>5000)return feedback('Save up to 5000 decisions in one draft.');
  edits=next;remember();$('edit').reset();selection();feedback(edits.size+' changes in this draft. Open Decisions to review or export.');
 };
 const change=(a,b)=>a===b?a:a+' → '+b;
 const current=()=>taxonomy.proposal(data,pair,edits,requestId);
 function decisions(){
  $('history').replaceChildren();$('draft').replaceChildren();
  for(const saved of data.history)for(const r of saved.edits){
   addRow('history',[saved.release+' / '+r.view.toUpperCase()+' / '+saved.request_id.slice(0,8),tipButton(r.accession),
    change(short(r.from_species),short(r.species)),change(r.from_genotype,r.genotype),r.note,taxonomy.status(data.tips[r.accession],r)]);
  }
  if(!data.history.length)addRow('history',['No saved proposals yet.']);
  for(const [id,r] of edits){
   const remove=button('Remove',()=>{edits.delete(id);remember();decisions();selection();feedback('')});
   remove.disabled=busy;
   addRow('draft',[tipButton(id),change(short(r.from_species),short(r.species)),change(r.from_genotype,r.genotype),
    r.view.toUpperCase(),r.note,remove]);
  }
  for(const id of ['clear','exportJSON','exportTSV','save','apply'])$(id).disabled=!edits.size||busy;
  $('save').hidden=$('apply').hidden=offline||!client;
  let note='Select tips in a verified public tree to start a draft.';
  if(edits.size){
   try{
    const groups=taxonomy.batch(data,edits);
    note=groups.length+' complete candidate clusters eligible for a separate genotype request. Saving a proposal alone leaves all labels unchanged.';
   }catch(error){note=error.message;$('apply').disabled=true}
  }
  if(offline)note+=' GitHub actions are disabled in this preview.';
  put('eligibility',note);
 }
 $('clear').onclick=()=>{if(confirm('Clear all local decisions for this tree pair?')){edits.clear();remember();decisions();selection();feedback('')}};
 $('exportJSON').onclick=()=>download('proposal.json',JSON.stringify(current(),null,2)+'\n','application/json');
 $('exportTSV').onclick=()=>{
  const p=current(),keys=Object.keys(p.edits[0]);
  tsv('decisions',[['genus','candidate','state_sha256','release','revision','nt_sha256','aa_sha256',...keys],
   ...p.edits.map(row=>[p.genus,data.target_version,p.state_sha256,p.release,p.revision,p.trees.nt,p.trees.aa,...keys.map(k=>row[k])])]);
 };
 async function submit(apply){
  if(busy||!client||!edits.size)return;
  try{
   const p=current(),groups=apply?taxonomy.batch(data,edits):[];
   if(!confirm(apply?'Request genotype updates for '+groups.length+' complete clusters ('+edits.size+
    ' accessions) in '+data.genus+' on dev? This submits a candidate annotation request.':
    'Commit '+edits.size+' proposed changes with your notes to the public dev branch for review? No assignment will change.'))return;
   busy=true;$('genus').disabled=true;decisions();selection();feedback('Checking the current candidate on dev...');
   const result=apply?await client.submit(groups):await client.submitTaxonomy(p);
   feedback((apply?'Genotype request submitted for processing. ':'Proposal saved for review. ')+result.request_id);
  }catch(error){feedback(error.message)}
  finally{busy=false;$('genus').disabled=false;decisions();selection()}
 }
 $('apply').onclick=()=>submit(true);$('save').onclick=()=>submit(false);
 load();
})();
