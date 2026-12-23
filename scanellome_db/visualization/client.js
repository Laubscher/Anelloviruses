'use strict';
const el=id=>document.getElementById(id);
const {mode,initial,sets,public:publicPage,latestPrimates}=JSON.parse(el('payload').textContent);
const changes=JSON.parse(el('comparison-data').textContent);
const reader=el('reader'),local=mode==='local',catalog=mode==='catalog',preview=mode==='preview';
const protein=(preview||mode==='tree')&&sets[initial]?.iqtree?JSON.parse(el('iq-aa')?.textContent||'null'):null;
const treeEngine=sets[initial]?.iqtree?.engine==='FastTree'?'FastTree':'IQ-TREE';
let molecule=protein&&new URLSearchParams(location.search).get('molecule')==='aa'?'aa':'nt';
let current=null,view=null,raw=null,serial=0;
let traits=null,lastGroupFilter='',lastSpeciesFilter='';
const githubSession=typeof mountGitHubAuth==='function'?mountGitHubAuth({el,publicPage}):null;
const editorOptions={auth:githubSession,el,reader,getRecord:()=>view,getTicket:()=>serial,getName:()=>current,publicPage};
const annotationEditor=typeof mountCandidateAnnotations==='function'?mountCandidateAnnotations(editorOptions):null;
const curator=typeof mountCandidateCuration==='function'?mountCandidateCuration(editorOptions,annotationEditor):null;
const original='<!DOCTYPE html>\n'+document.documentElement.outerHTML;
const targetIQ=typeof mountTargetIQ==='function'?mountTargetIQ({...editorOptions,record:sets[initial]}):null;
// Keep the source record and its curation contexts intact across tree changes.
function topologyRecord(record){
 if(!protein)return record;
 const aa=molecule==='aa',base=record.json;
 const meta={...base.meta,title:base.meta.title+' - '+treeEngine+' '+molecule.toUpperCase(),
  description:aa?protein.description:base.meta.description,
  scanellome:{...base.meta.scanellome,molecule,iqtree:record.iqtree}};
 return {...record,molecule,newick:aa?protein.newick:record.newick,
  json:{...base,meta,tree:aa?protein.tree:base.tree}};
}
function moleculeURL(kind){
 const url=new URL(location.href);
 url.searchParams.set('molecule',kind);
 return url.href;
}
function moleculeControls(){
 const other=molecule==='aa'?'nt':'aa';
 el('moleculeNavigation').hidden=false;
 for(const kind of ['nt','aa']){
  const button=el('tree'+kind.toUpperCase());
  button.setAttribute('aria-pressed',String(molecule===kind));
  button.onclick=()=>{
   if(kind===molecule)return;
   molecule=kind;
   // Some browsers disallow URL updates on standalone file:// pages.
   try{window.history.replaceState(window.history.state,'',moleculeURL(kind))}catch{}
   return display(current,{group:lastGroupFilter,species:lastSpeciesFilter});
  };
 }
 el('otherTree').href=moleculeURL(other);
 el('otherTree').textContent='Open '+other.toUpperCase()+' in new tab ↗';
 for(const link of document.querySelectorAll('#candidatesNav + a, #candidateDetails nav[aria-label="Candidate groups"] a')){
  const url=new URL(link.href);
  url.searchParams.set('molecule',molecule);
  link.href=url.href;
 }
}
function branchSupport(win){
 const hover=win.scanHover;
 if(typeof hover!=='function')return;
 win.scanHover=(React,node)=>{
  const changes=hover(React,node);
  const attrs=node.node_attrs;
  let label;
  if(treeEngine==='FastTree'){
   const local=attrs?.sh_like?.value;
   if(!Number.isFinite(local))return changes;
   label='SH-like local support '+local;
  }else{
   const sh=attrs?.sh_alrt?.value,uf=attrs?.ufboot?.value;
   if(!Number.isFinite(sh)||!Number.isFinite(uf))return changes;
   label='SH-aLRT '+sh+'% - UFBoot '+uf+'%';
  }
  return React.createElement(React.Fragment,null,
   React.createElement('div',{className:'scan-hover'},label),changes);
 };
}
function displayDataset(record){
 const dataset=JSON.parse(JSON.stringify(record.json));
 // Auspice treats the literal "Unassigned" as missing and drops it from filters.
 const showNoHits=(record.preview?.whole_tree||record.preview?.targeted)&&record.preview.no_hit_accessions?.length;
 const displayLabel=value=>showNoHits&&value==='Unassigned'?'Unclassified (no hit)':value;
 const short=value=>{
  const prefix=record.name;
  return typeof value==='string'&&prefix&&value.startsWith(prefix)&&['_','-',' '].includes(value[prefix.length])?value.slice(prefix.length+1):value;
 };
 const meta=dataset.meta,stack=[dataset.tree],ictvLabels={'true':'Recognized','false':'Not recognized'};
 let hasStatus=false;
 while(stack.length){
  const node=stack.pop(),attrs=node.node_attrs||{};
  if(attrs.species)attrs.species.value=displayLabel(short(attrs.species.value));
  if(showNoHits&&attrs.group)attrs.group.value=displayLabel(attrs.group.value);
  if(node.children?.length){stack.push(...node.children);continue}
  if(!attrs.ictv)continue;
  const status=ictvLabels[String(attrs.ictv?.value).toLowerCase()]||'Unknown';
  attrs.ictv={value:status};
  if(status!=='Unknown')hasStatus=true;
 }
 const colors=meta.colorings||[];
 for(const row of colors){
  if(row.key==='species'){
   row.title='Species';
   if(row.scale)row.scale=row.scale.map(([name,color])=>[displayLabel(short(name)),color]);
  }
  if(row.key==='group'){
   row.title='Group';
   if(showNoHits&&row.scale)row.scale=row.scale.map(([name,color])=>[displayLabel(name),color]);
  }
 }
 if(hasStatus){
  meta.colorings=colors.filter(row=>row.key!=='ictv');
  meta.colorings.push({key:'ictv',type:'categorical',title:'ICTV status',scale:[['Recognized','#168678'],['Not recognized','#a77025'],['Unknown','#8495a2']]});
  meta.filters=[...new Set([...(meta.filters||[]),'ictv'])];
 }
 return dataset;
}
function treeTraits(record){
 const groups=new Map(),species=new Map(),pending=[record.json.tree];
 while(pending.length){
  const node=pending.pop();
  if(node.children?.length){pending.push(...node.children);continue}
  const taxon=node.node_attrs?.species?.value,group=node.node_attrs?.group?.value;
  if(typeof taxon!=='string')continue;
  species.set(taxon,(species.get(taxon)||0)+1);
  if(typeof group!=='string'||!group)continue;
  if(!groups.has(group))groups.set(group,{count:0,species:new Map()});
  const item=groups.get(group);item.count++;
  item.species.set(taxon,(item.species.get(taxon)||0)+1);
 }
 return {groups,species};
}
function groupSpecies(traits,selected){
 if(!selected)return traits.species;
 const result=new Map();
 for(const name of selected.split(',')){
  const group=traits.groups.get(name);
  if(group)for(const [species,count] of group.species)result.set(species,(result.get(species)||0)+count);
 }
 return result;
}
function navigationQuery(group,species,grouped=true){
 const query=new URLSearchParams({lang:'en'});
 if(grouped){
  if(group)query.set('f_group',group);
  if(species)query.set('f_species',species);
  query.set('c',group||species?'species':'group');
 }
 return '?'+query.toString();
}
function fillOptions(select,rows,allLabel,selected){
 select.replaceChildren(new Option(allLabel,''));
 for(const [name,count] of [...rows].sort((a,b)=>a[0].localeCompare(b[0],'en',{numeric:true}))){
  select.add(new Option(name+' ('+count+')',name));
 }
 if(selected&&!rows.has(selected)){
  const option=new Option('Custom selection in Auspice','__custom__');option.disabled=true;select.add(option);
  select.value='__custom__';
 }else select.value=selected||'';
}
function setGroupControls(group='',species=''){
 const available=traits?.groups.size>0;
 lastGroupFilter=group;lastSpeciesFilter=species;
 el('groupNavigation').hidden=!available;
 if(!available)return;
 el('groupPickerLabel').hidden=!!(preview&&sets[current]?.preview?.group);
 fillOptions(el('groupPicker'),new Map([...traits.groups].map(([name,info])=>[name,info.count])),'All groups',group);
 fillOptions(el('speciesPicker'),groupSpecies(traits,group),'All species',species);
}
function escapeHTML(text){
 const t=document.createElement('span');t.textContent=String(text);return t.innerHTML.replaceAll('"', '&quot;').replaceAll("'", '&#39;');
}
function save(name,body,type='text/plain'){
 const blob=URL.createObjectURL(new Blob([body],{type:type+';charset=utf-8'}));
 const link=document.createElement('a');link.href=blob;link.download=name;link.click();
 setTimeout(()=>URL.revokeObjectURL(blob),5000);
}
function gotoTree(key){
 if(preview)return;
 if(local)location.hash=key||'catalog';
 else if(!key){if(!catalog)location.href='../index.html'}
 else location.href=(catalog?'phylogeny/':'')+key+'.html'+(protein?'?molecule='+molecule:'');
}
el('home').onclick=()=>gotoTree('');
el('picker').onchange=()=>gotoTree(el('picker').value);
el('license').onclick=()=>el('notices').showModal();
el('about').onclick=()=>el('method').showModal();
const menuToggle=el('menuToggle'),treeFocus=el('treeFocus'),treeBars=el('treeBars');
function setMenu(open){
 menuToggle.setAttribute('aria-expanded',String(open));
}
menuToggle.onclick=()=>setMenu(menuToggle.getAttribute('aria-expanded')!=='true');
function dismissMenu(event){
 if(!menuToggle.contains(event.target)&&!el('siteLinks').contains(event.target))setMenu(false);
}
addEventListener('pointerdown',dismissMenu);
addEventListener('focusin',dismissMenu);
addEventListener('keydown',event=>{
 if(event.key==='Escape'&&menuToggle.getAttribute('aria-expanded')==='true'){
  setMenu(false);menuToggle.focus();
 }
});
let barsAutoHidden=false;
function setTreeBars(visible,auto=false){
 treeBars.hidden=!visible;
 barsAutoHidden=!visible&&auto;
 treeFocus.setAttribute('aria-expanded',String(visible));
 treeFocus.title=visible?'Hide tree controls':'Show tree controls';
 treeFocus.setAttribute('aria-label',treeFocus.title);
}
treeFocus.onclick=()=>setTreeBars(treeBars.hidden);
function followTreeScroll(doc){
 let previous=0;
 doc.addEventListener('scroll',event=>{
  const panel=event.target;
  if(panel.nodeType!==1||!panel.contains(doc.getElementById('tips')))return;
  const top=panel.scrollTop;
  if(top<8&&barsAutoHidden)setTreeBars(true);
  else if(top>previous&&top>48&&!treeBars.hidden&&!el('candidateDetails')?.open)setTreeBars(false,true);
  previous=top;
 },{capture:true,passive:true});
}
function noHitAccessions(v){
 const p=v?.preview;
 return preview&&(p?.whole_tree||p?.targeted)&&Array.isArray(p.no_hit_accessions)?p.no_hit_accessions:[];
}
function multipleAccessions(v){
 const p=v?.preview;
 return preview&&(p?.whole_tree||p?.targeted)&&Array.isArray(p.multiple_species_accessions)?p.multiple_species_accessions:[];
}
function pairMethods(v){
 const iq=v.iqtree,unit=v.molecule==='aa'?'amino acid':'nucleotide';
 const fast=treeEngine==='FastTree';
 const support=fast?'SH-like local support on a scale from 0 to 1':
  'SH-aLRT ('+Number(iq.sh_alrt)+' replicates) and ultrafast bootstrap (UFBoot, '+Number(iq.ufboot)+' replicates) support';
 return '<p>'+treeEngine+' '+escapeHTML(iq.version)+' inferred two '+(fast?'approximate ':'')+'maximum-likelihood trees on the same tips, one from nucleotides (NT, '+escapeHTML(iq.models.nt)+') and one from proteins (AA, '+escapeHTML(iq.models.aa)+'). Neither determines the classification.</p>'+
  '<p>The current '+v.molecule.toUpperCase()+' tree is midpoint-rooted for display. Divergence is measured in substitutions per '+unit+' site. Hover over an internal branch to see available '+support+'.</p>'+
  (v.preview?.whole_tree?'':'<p>The tree selector changes the topology. Both AA and NT mutation comparisons use the selected topology. The two alignment downloads are shared between trees.</p>');
}
function setPreviewInfo(v){
 const noHits=noHitAccessions(v),multiple=multipleAccessions(v),pending=noHits.length+multiple.length;
 const p=v.preview,title=escapeHTML(v.name),species=Object.keys(v.species).filter(key=>!noHits.length||key!=='Unassigned').length;
 const label=el('noHitPickerLabel'),picker=el('noHitPicker');
 label.hidden=!pending;
 if(pending){
  label.dataset.hasMultiple=String(multiple.length>0);
  el('noHitCount').textContent=(multiple.length?'Review':'No hit')+' ('+pending+')';
  picker.replaceChildren(new Option('Locate…',''));
  for(const [title,keys] of [['▲ Multiple species',multiple],['◆ No hit',noHits]]){
   if(!keys.length)continue;
   const group=document.createElement('optgroup');
   group.label=title+' ('+keys.length+')';
   group.append(...keys.map(name=>new Option(name,name)));
   picker.append(group);
  }
 }
 el('detailInfo').hidden=false;
 const snapshot=v.candidate_snapshot;
 const allSequences=p.input_kind==='candidate_sequences',group=p.group?' - group '+escapeHTML(p.group):'';
 el('mt').textContent=v.name+(p.group?' - group '+p.group:'')+' - Provisional tree'+(snapshot?' - generation '+snapshot.generation:'');
 el('summary').innerHTML='<b>'+Number(v.r)+' candidate representatives</b><span class="speciesCount">'+Number(v.n)+' sequences - '+species+' species labels</span><span class="revision">'+title+group+' - '+escapeHTML(v.version)+'</span>';
 if(p.targeted){
  el('mt').textContent=v.name+' - Targeted IQ-TREE review - generation '+p.generation;
  el('genusMethods').innerHTML='<h3>Selected tips only</h3><p>This review covers '+Number(v.n)+' selected tips, including '+pending+' awaiting review. It does not alter assignments or publish a release.</p>'+
   '<h3>Reason for review</h3><p style="white-space:pre-wrap;overflow-wrap:anywhere">'+escapeHTML(p.reason)+'</p>'+
   (pending?'<p>Pink diamonds mark tips with no hit. Orange triangles mark matches to multiple species. Use the review selector to locate these tips.</p>':'')+
   '<h3>Tree construction</h3>'+pairMethods(v);
  return;
 }
 if(p.whole_tree){
  el('mt').textContent=v.name+' - Full candidate tree '+v.version;
  el('genusMethods').innerHTML='<h3>Full candidate tree</h3><p>This view uses the whole-genus tree from the candidate report. The midpoint root is for display. Filters keep the original branches and group labels.</p><p>Stars identify the '+Number(v.r)+' representatives in this tree. Group review highlights tips reported by the whole-genus check. The check covers whole species nested in a different group. The placement alone does not establish misclassification or recombination.</p>'+
   (v.molecule?'<h3>Tree construction</h3>'+pairMethods(v):'')+
   '<h3>Downloads</h3><p>The Newick is the original tree from the report. The Auspice JSON includes the display root and metadata. Both contain all '+Number(v.n)+' tips. Alignment and mutation details are available in the separate group views.</p>';
  if(multiple.length)el('genusMethods').innerHTML+='<h3>Multiple species</h3><p>Orange triangles mark accessions matching multiple species. Use Review to locate one, inspect the recorded 3SEQ result and choose a decision. Pending accessions are shown in the full tree only. They are excluded from the candidate FASTA and group checks.</p>';
  if(noHits.length)el('genusMethods').innerHTML+='<h3>No hit</h3><p>Pink diamonds mark unassigned accessions awaiting review. Choose an accession to open its details. If a filter hides it, the full tree reopens.</p>';
  return;
 }
 const aligner=v.aligner?' '+escapeHTML(v.aligner):'',strategy=v.method?' ('+escapeHTML(v.method)+')':'';
 const fasttree=v.fasttree?' '+escapeHTML(v.fasttree):'';
 const translation=v.translation||{},counts=translation.counts||{};
 const proteinX=translation.policy==='protein-x'||v.alignment==='protein-x';
 const translationMethod=proteinX?
  '<p>Unresolved codons and certain internal stops use X in the protein alignment only. Their original nucleotides are retained in the codon alignment. Noncanonical start codons are translated as observed. Only guaranteed terminal stop codons are omitted; missing or unresolved terminal boundaries remain for review. Sequences must keep a complete codon frame.</p><p>X contributes no observed amino-acid state to mutation inference and is excluded from comparable AA sites for that sequence. Resolved nucleotides at the same codon may still contribute to NT comparisons.</p>':
  '<p>Strict ORF1 translation was used. Terminal stop codons were omitted.</p>';
 const diagnosticsLink=v.candidate_publication?'See the Review and Tree snapshot links above for the complete input report.':'See inputs.json in the tree output folder for the complete input report.';
 const review=translation.policy?
  '<h3>Translation review</h3><p>X codons: '+Number(counts.x_codons||0)+'; ambiguous codons: '+Number(counts.ambiguous_codons||0)+'; certain internal stops: '+Number(counts.internal_stops||0)+'; noncanonical starts: '+Number(counts.noncanonical_starts||0)+'; missing or unresolved terminal stops: '+Number(counts.missing_terminal_stops||0)+'; terminal stops removed: '+Number(counts.terminal_stops_removed||0)+'.</p><p>Codon diagnostics use positions in the original input sequence, starting at 1. '+diagnosticsLink+'</p>':'';
 el('genusMethods').innerHTML='<h3>Candidate '+(allSequences?'sequence':'representative')+' tree</h3><p>'+escapeHTML(p.label)+'. This tree contains '+Number(v.n)+' retained sequences'+(p.group?' from group '+escapeHTML(p.group):'')+' supplied in <code>'+escapeHTML(p.source_label)+'</code>, including '+Number(v.r)+' representatives. '+(allSequences?'Sequences held for review are listed separately.':'This is a representative-only export, not the complete genus database.')+' It is not a published release.</p>'+
 '<p>Species and group labels are copied from the candidate FASTA metadata. Stars mark representatives; circles mark other accessions. '+(allSequences?'A thick magenta border marks representatives absent from the latest published genus FASTA. Published representatives keep their black border. The fill color follows the selected trait. ':'')+'A star does not indicate approval. Filtering keeps the original tree, root and alignment coordinates.</p>'+
 (p.reused_tree===true?'<p>The genotype annotations were updated while retaining the existing alignment, tree and inferred mutations.</p>':'')+'<h3>Tree construction</h3><p>MAFFT'+aligner+strategy+' aligned the translated ORF1 proteins. Each aligned amino acid was replaced by its original codon, with three gaps for each protein gap.</p>'+translationMethod+
 (v.molecule?pairMethods(v):'<p>FastTree'+fasttree+' inferred the tree from this nucleotide alignment under GTR + CAT. The tree is midpoint-rooted for display. Divergence is measured in substitutions per nucleotide site.</p>')+review+
 '<p>Tree placement alone cannot confirm a species assignment or recombination.</p>'+
 (!v.molecule&&v.alternatives?'<p>FastTree found better local alternatives for '+Number(v.alternatives)+' of '+Number(v.splits)+' tested splits.</p>':'');
}
function treeReview(review){
 if(!review)return '';
 const notes=[];
 if(review.acg_starts)notes.push('Sequences translated with their original ACG start - '+Number(review.acg_starts)+'.');
 if(review.with_x)notes.push('Sequences with unresolved amino acids (X) - '+Number(review.with_x)+'. The codon alignment retains the original nucleotides.');
 let html=notes.length?'<p>'+notes.join(' ')+'</p>':'';
 if(!review.exclusions.length)return html;
 const labels=new Map([
  ['orf1_frame','Incomplete reading frame'],['orf1_boundaries','Invalid ORF1 boundaries'],
  ['orf1_translation','Internal stop codon'],
  ['blocked_accession','Blocked in the accession registry'],['missing_representative','Missing from the database'],
  ['representative_sequence','Sequence differs from the released representative']
 ]);
 const reasons=new Map(),reps=new Set(review.omitted_representatives);
 for(const {accession,code} of review.exclusions){
  const key=accession||'Unknown accession';
  if(!reasons.has(key))reasons.set(key,new Set());
  reasons.get(key).add(labels.get(code)||String(code).replaceAll('_',' '));
 }
 const rows=[...reasons].map(([key,codes])=>'<tr><th scope="row">'+escapeHTML(key)+(reps.has(key)?' (representative)':'')+'</th><td>'+escapeHTML([...codes].join(', '))+'</td></tr>');
 return html+'<details><summary>Entries omitted from the tree</summary><div class="omissions"><table><thead><tr><th scope="col">Accession</th><th scope="col">Reason</th></tr></thead><tbody>'+rows.join('')+'</tbody></table></div></details>';
}
function setInfo(v){
 if(preview)return setPreviewInfo(v);
 const star='<span class="starIcon" aria-hidden="true">★</span> ';
 const method=el('genusMethods'),summary=el('detailInfo');
 summary.hidden=false;
 const nsp=Object.keys(v.species).length;
 const title=escapeHTML(v.name);
 const source='https://github.com/Laubscher/Anelloviruses/tree/' +encodeURIComponent(v.revision)+'/src'+(traits.groups.size?'':'/db_'+title+'-NA');
 const rep='https://github.com/Laubscher/Anelloviruses/blob/' +encodeURIComponent(v.revision)+'/FASTA/'+title+'_' +escapeHTML(v.repVersion)+'.fasta';
 el('mt').textContent=v.name+' - '+v.version+(v.molecule?' - '+treeEngine+' '+v.molecule.toUpperCase():'');
 el('summary').innerHTML='<b>'+star +Number(v.r)+' representatives</b><span class="speciesCount">' +Number(v.n)+' accessions - '+nsp+' species</span><span class="revision">' +title+' - ' +escapeHTML(v.version)+'</span>';
 const species=Object.entries(v.species).sort((a,b)=>a[0].localeCompare(b[0],'en',{numeric:true})).map(([name,count])=>escapeHTML(name)+' (' +Number(count)+')').join(' - ');
 const review=v.review;
 const filtered=review&&(review.omitted_files||review.omitted_representatives.length);
 const heading=filtered?'Genus tree':'Complete genus tree';
 const folders='<a href="'+source+'" target="_blank" rel="noreferrer">'+title+' species folders</a>';
 const coverage=filtered?'This tree includes '+Number(v.n)+' accessions from '+Number(review.database_files)+' individual FASTA files in the '+folders+'.':'All '+Number(v.n)+' accessions from the '+folders+' are included in this tree.';
 const stars=review?.omitted_representatives.length?Number(v.r)+' of '+Number(review.released_representatives):'the '+Number(v.r);
 method.innerHTML='<h3>'+heading+'</h3><p>'+coverage+' Each accession has its own tip, including accessions that share an identical sequence. There are ' +Number(v.unique)+' distinct ORF1 sequences.</p>'+
 '<p>'+species+'</p><p>Stars mark '+stars+' <a target="_blank" rel="noreferrer" href="'+rep+'">representatives from ' +escapeHTML(v.repVersion)+'</a>. Their color follows the selected trait.</p>'+treeReview(review)+
 '<h3>Tree construction</h3><p>MAFFT '+escapeHTML(v.aligner)+' ('+escapeHTML(v.method)+') aligned the translated ORF1 proteins for this genus. Each aligned amino acid was replaced by its original codon, with three gaps for each protein gap. Terminal stop codons were omitted.</p>'+
 (v.molecule?pairMethods(v):'<p>FastTree '+escapeHTML(v.fasttree)+' used the resulting nucleotide alignment to infer the tree by approximate maximum likelihood under GTR + CAT. The tree is midpoint-rooted for display. Divergence is measured in substitutions per nucleotide site.</p>')+
 '<p>Species labels follow the database at revision <code>'+escapeHTML(v.revision.slice(0,8))+'</code>. Only internal branches with a single species among their descendants take that species color. The initial assignment remains unchanged when filtering. Tree placement alone cannot confirm a species assignment or recombination.</p>'+
 (!v.molecule&&v.alternatives?'<p>FastTree found better local alternatives for ' +Number(v.alternatives)+' of ' +Number(v.splits)+' tested splits.</p>':'')
}
async function decompress(encoded){
 const packed=Uint8Array.fromBase64?Uint8Array.fromBase64(encoded):Uint8Array.from(atob(encoded),s=>s.charCodeAt(0));
 return inflate(new Blob([packed])).text();
}
function inflate(blob){
 return new Response(blob.stream().pipeThrough(new DecompressionStream('gzip')));
}
const assetCache=new Map();
async function treeAsset(ref,name,group=''){
 let page=location.pathname.split('/').pop().replace(/\.html$/,'');
 if(group&&/^[A-Z]+$/.test(group)&&page.endsWith('-whole'))page=page.slice(0,-5)+group.toLowerCase();
 if(!/^https?:$/.test(location.protocol)||!/^[a-z]+(?:-[a-z]+)?$/.test(page)||
    !/^[0-9a-f]{64}$/.test(ref?.sha256)||ref.url!=='data/'+page+'/'+name+'.bin?v='+ref.sha256.slice(0,16)){
  throw new Error('Invalid tree data link. Open the current tree on the website.');
 }
 if(!globalThis.crypto?.subtle)throw new Error('Open this tree over HTTPS to verify the download.');
 const key=ref.url;
 if(assetCache.has(key))return assetCache.get(key);
 const pending=(async()=>{
  const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),45000);
  try{
   const response=await fetch(new URL(key,location.href),{mode:'same-origin',credentials:'omit',redirect:'error',signal:controller.signal});
   if(!response.ok)throw new Error();
   const bytes=await response.arrayBuffer();
   const digest=await crypto.subtle.digest('SHA-256',bytes);
   const hex=Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,'0')).join('');
   if(hex!==ref.sha256)throw new Error();
   const packed=new Blob([bytes]);
   return name.startsWith('changes-')?await inflate(packed).json():packed;
  }catch{
   throw new Error('Could not load or verify the tree data. Check your connection or refresh this page.');
  }finally{clearTimeout(timer)}
 })();
 if(assetCache.size>=4)assetCache.delete(assetCache.keys().next().value);
 assetCache.set(key,pending);
 try{return await pending}
 catch(error){if(assetCache.get(key)===pending)assetCache.delete(key);throw error}
}
async function readAlignment(record,label,group=''){
 const source=record.fasta[label];
 if(typeof source==='string')return new Response(await decompress(source));
 return inflate(await treeAsset(source,label,group));
}
const memberIndexes=new WeakMap();
window.scanGetCluster=function(ticket,accession){
 const context=view?.annotation_context,published=view?.candidate_publication;
 if(ticket!==serial||!preview||published?.status!=='current'||!context?.clusters||
    context.schema!=='scanellome-candidate-annotation-context-v1'||context.genus!==view.name||
    !published.state_sha256||published.state_sha256!==context.state_sha256||
    context.generation!==published.generation)return null;
 if(!memberIndexes.has(view)){
  const index=new Map(),invalid=new Set();
  const clusters=new Map(Object.entries(context.clusters));
  for(const [rep,projected] of Object.entries(view.projected_clusters||{})){
   if(!Array.isArray(projected?.members)||!projected.members.every(id=>Object.hasOwn(view.cluster_orf1||{},id)))continue;
   const regular=clusters.get(rep);
   if(regular&&!regular.members?.every(id=>projected.members.includes(id)))continue;
   clusters.set(rep,{...projected,projected:true});
  }
  for(const [rep,cluster] of clusters){
   if(cluster?.representative!==rep||!Array.isArray(cluster.members)||
      cluster.members.length!==cluster.count||!cluster.members.includes(rep))continue;
   for(const key of cluster.members){
    if(typeof key!=='string'||index.has(key)){
     invalid.add(index.get(key));invalid.add(cluster);
    }
    index.set(key,cluster);
   }
  }
  for(const [key,cluster] of index)if(invalid.has(cluster))index.delete(key);
  memberIndexes.set(view,index);
 }
 const cluster=memberIndexes.get(view).get(accession);
 if(!cluster)return null;
 const result={representative:cluster.representative,members:cluster.members.slice()};
 if(cluster.projected)result.projected=true;
 return result;
};
function comparisonTable(){
 return view?.molecule==='aa'?protein.comparison:changes[current];
}
if(typeof mountClusterView==='function')mountClusterView(editorOptions,annotationEditor);
window.scanLoadChanges=async function(ticket,name){
 const data=comparisonTable(),part=data?.summary?.[name]?.[0];
 if(ticket!==serial||typeof name!=='string'||!Number.isInteger(part)||part<0||!data.parts?.[part]){
  throw new Error('Mutation details are unavailable for this selection.');
 }
 const chunk=await treeAsset(data.parts[part],(view.molecule==='aa'?'changes-aa-':'changes-')+part);
 if(ticket!==serial||!Array.isArray(chunk.nodes?.[name]))throw new Error('Reopen this branch in the current tree.');
 return {row:chunk.nodes[name],gaps:chunk.gaps?.[name]};
};
async function unpack(){
 if(!raw)raw=(async()=>{
  if(!window.SCAN_READER)throw new Error('Reader file not found');
  return decompress(window.SCAN_READER)
 })();
 return raw;
}
function controls(loading){
 for(const id of ['reset','about','json','nwk','source','aa','codons','license','groupPicker','speciesPicker','noHitPicker','fullGenus'])el(id).disabled=loading;
 if(protein)el('treeNT').disabled=el('treeAA').disabled=loading;
}
function showCatalog(){
 ++serial;current=null;view=null;reader.hidden=true;el('catalogue').hidden=false;
 document.title='SCANellome Database';el('home').setAttribute('aria-pressed','true');el('picker').value='';
 for(const id of ['picker','reset','about','treeFocus','detailInfo','opening','groupNavigation'])el(id).hidden=true;
}
async function display(id,navigation={}){
 if(!Object.hasOwn(sets,id))return showCatalog();
 const ticket=++serial;
 if(current!==id||barsAutoHidden)setTreeBars(true);
 treeFocus.hidden=false;
 current=id;view=topologyRecord(sets[id]);
 if(protein){reader.hidden=true;moleculeControls()}
 const noHits=noHitAccessions(view),multiple=multipleAccessions(view);
 const locate=multiple.includes(navigation.multiple_species)?navigation.multiple_species:
  noHits.includes(navigation.no_hit)?navigation.no_hit:undefined;
 const reviewable=location.protocol==='file:'?[]:[
  ...noHits.filter(key=>Object.hasOwn(view.curation_context?.no_hits||{},key)),
  ...multiple.filter(key=>typeof multipleTipCase==='function'&&multipleTipCase(view,key))
 ];
 const dataset=displayDataset(view);
 traits=treeTraits({json:dataset});
 setGroupControls(navigation.group||'',navigation.species||'');
 if(el('catalogue'))el('catalogue').hidden=true;
 el('opening').textContent='Opening tree…';el('opening').hidden=false;
 el('home').setAttribute('aria-pressed','false');el('picker').value=id;
 el('picker').hidden=el('reset').hidden=el('about').hidden=false;controls(true);
 if(preview)el('picker').hidden=true;
 document.title=view.json.meta.title+(preview&&!view.preview.targeted?' - Provisional tree':'')+' - SCANellome Database';reader.title=view.json.meta.title+' in Auspice';
 setInfo(view);
 el('alignmentStatus').hidden=true;
 try{
  const data=comparisonTable();
  const [base,comparisons]=await Promise.all([unpack(),typeof data==='string'?decompress(data):
   data?JSON.stringify({columns:data.columns,root:data.root,summary:data.summary}):'{}']);
  if(ticket!==serial)return;
  const tree=JSON.stringify(dataset).replaceAll('<','\\u003c');
  const markup=base.replace(/(id="auspice-dataset">)[^<]*/,(_,start)=>start+tree)
    .replace(/(id="scan-navigation">)[^<]*/,(_,start)=>start+JSON.stringify({query:navigationQuery(navigation.group||(preview?view.preview.group:'')||'',navigation.species||'',traits.groups.size>0),ticket,locate,exemplars:view.exemplars,reviewable:reviewable.length?reviewable:undefined,annotations:annotationEditor?.available()===true,editHost:annotationEditor?.available()===true&&!!view.annotation_context?.hosts,curation:curator?.available()===true}).replaceAll('<','\\u003c'))
    .replace('window.SCAN_NAME="scanellome";',()=> 'window.SCAN_NAME='+JSON.stringify(id)+';')
    .replace('<title>SCANellome Database</title>',()=>'<title>'+escapeHTML(view.json.meta.title)+'</title>')
    .replace(/(id="scan-comparisons">)[^<]*/,(_,start)=>start+comparisons.replaceAll('<','\\u003c'));
  const info=typeof data==='string'?JSON.parse(comparisons):data||{};
  if(info.columns){
   const [[aa,aaLen],[nt,ntLen]]=info.columns;
   el('comparison-size').textContent='In '+view.name+', at least two sequences have a known state in '+aa+' of '+aaLen+' AA columns and '+nt+' of '+ntLen+' NT columns.';
  }
  reader.hidden=false;reader.srcdoc=markup;
 }catch(e){
  if(ticket!==serial)return;
  if(protein)el('treeNT').disabled=el('treeAA').disabled=false;
  el('opening').textContent='Unable to open this tree. Use a current version of Chrome, Firefox or Edge and check the viewer files.';el('reset').disabled=false
 }
}
reader.addEventListener('load',()=>{
 const doc=reader.contentDocument;
 if(!current||!doc?.getElementById('auspice-dataset')||reader.contentWindow.SCAN_NAME!==current)return;
 if(protein){
  if(JSON.parse(doc.getElementById('scan-navigation').textContent).ticket!==serial)return;
  branchSupport(reader.contentWindow);
  targetIQ?.attach(reader.contentWindow);
 }
 followTreeScroll(doc);
 el('terms').textContent=doc.getElementById('auspice-licenses').textContent;
 controls(false);el('opening').hidden=true;
});
el('reset').onclick=()=>display(current);
el('fullGenus').onclick=()=>display(current);
el('noHitPicker').onchange=()=>{
 const accession=el('noHitPicker').value;
 el('noHitPicker').value='';
 const multiple=multipleAccessions(view).includes(accession);
 if(!multiple&&!noHitAccessions(view).includes(accession))return;
 if(!reader.contentWindow.scanLocateReview?.(accession))display(current,multiple?{multiple_species:accession}:{no_hit:accession});
};
el('groupPicker').onchange=()=>display(current,{group:el('groupPicker').value});
el('speciesPicker').onchange=()=>display(current,{group:lastGroupFilter,species:el('speciesPicker').value});
addEventListener('message',event=>{
 if(event.source!==reader.contentWindow||event.data?.type!=='scanellome-navigation'||event.data.name!==current||event.data.ticket!==serial)return;
 const query=new URLSearchParams(event.data.query);
 setGroupControls(query.get('f_group')||'',query.get('f_species')||'');
});
const filename=()=>'SCANellome-'+view.name+(preview&&view.preview.group?'-group-'+view.preview.group:'')+'-'+view.version+(view.preview?.whole_tree?'-full-tree':view.preview?.targeted?'-targeted':preview?'-preview':'');
const treeFilename=()=>filename()+(view.molecule?'-'+treeEngine+'-'+view.molecule.toUpperCase():'');
el('json').onclick=()=>save(treeFilename()+'.json',JSON.stringify(view.json),'application/json');
el('nwk').onclick=()=>save(treeFilename()+'.nwk',view.newick);
for(const k of ['aa','codons'])el(k).onclick=async()=>{
 const ticket=serial,name=filename()+'-ORF1-'+k+'.aligned.fasta',status=el('alignmentStatus');
 status.textContent='Preparing alignment…';status.hidden=false;
 el('aa').disabled=el('codons').disabled=true;
 try{
  const response=await readAlignment(view,k);
  const data=await response.blob();
  if(ticket!==serial)return;
  save(name,data);
  status.hidden=true;
 }catch(error){
  if(ticket===serial)status.textContent='Alignment unavailable. '+error.message+' Try the download again.';
 }finally{
  if(ticket===serial)el('aa').disabled=el('codons').disabled=false;
 }
};
el('source').onclick=()=>{
 const doc=reader.contentDocument,source=JSON.parse(doc.getElementById('offline-source').textContent);
 save('SCANellome-viewer-source.json',JSON.stringify({...source,outer_html:original,licenses:doc.getElementById('auspice-licenses').textContent},null,2),'application/json');
};
async function refreshPrimates(){
 const base='https://github.com/Laubscher/Anelloviruses/releases/tag/';
 const link=document.querySelector('.entries a[href^="'+base+'Anellovirus_"]');
 if(!link||!latestPrimates)return;
 const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),5000);
 try{
  const response=await fetch(latestPrimates,{credentials:'omit',redirect:'error',signal:controller.signal});
  if(!response.ok)return;
  const release=await response.json();
  if(release.draft!==false||release.prerelease!==false||typeof release.tag_name!=='string')return;
  const pattern=/^Anellovirus_(20[0-9]{2})\.([1-9][0-9]*)$/;
  const next=pattern.exec(release.tag_name),current=pattern.exec(link.href.slice(base.length));
  if(!next||!current||next[1]<current[1]||(next[1]===current[1]&&Number(next[2])<=Number(current[2])))return;
  link.href=base+release.tag_name;
  link.textContent=release.tag_name+' (Primates)';
 }catch{
  // The deployed version remains available offline and when GitHub limits requests.
 }finally{clearTimeout(timer)}
}
function route(){
 for(const dialog of document.querySelectorAll('dialog[open]'))dialog.close();
 if(local){const key=location.hash.slice(1).toLowerCase();if(Object.hasOwn(sets,key))display(key);else showCatalog()}
 else if(catalog)showCatalog();else{
  const query=new URLSearchParams(location.search);
  display(initial,{no_hit:query.get('no_hit'),multiple_species:query.get('multiple_species')});
  curator?.initStartAlerts(query.has('no_hit')||query.has('multiple_species')?null:query.get('start_alert'));
 }
}
if(catalog)addEventListener('pageshow',refreshPrimates);
if(local)addEventListener('hashchange',route);
route();
