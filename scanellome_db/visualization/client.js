'use strict';
const el=id=>document.getElementById(id);
const {mode,initial,sets}=JSON.parse(el('payload').textContent);
const changes=JSON.parse(el('comparison-data').textContent);
const reader=el('reader'),local=mode==='local',catalog=mode==='catalog';
let current=null,view=null,raw=null,serial=0,markup='',source='';
const original='<!DOCTYPE html>\n'+document.documentElement.outerHTML;
function escapeHTML(text){
 const t=document.createElement('span');t.textContent=String(text);return t.innerHTML.replaceAll('"', '&quot;').replaceAll("'", '&#39;');
}
function save(name,body,type='text/plain'){
 const blob=URL.createObjectURL(new Blob([body],{type:type+';charset=utf-8'}));
 const link=document.createElement('a');link.href=blob;link.download=name;link.click();
 setTimeout(()=>URL.revokeObjectURL(blob),5000);
}
function gotoTree(key){
 if(local)location.hash=key||'catalog';
 else if(!key){if(!catalog)location.href='../index.html'}
 else location.href=(catalog?'phylogeny/':'')+key+'.html';
}
el('home').onclick=()=>gotoTree('');
el('picker').onchange=()=>gotoTree(el('picker').value);
el('license').onclick=()=>el('notices').showModal();
el('about').onclick=()=>el('method').showModal();
function setInfo(v){
 const star='<span class="starIcon" aria-hidden="true">★</span> ';
 const method=el('genusMethods'),summary=el('detailInfo');
 summary.hidden=false;
 const nsp=Object.keys(v.species).length;
 const title=escapeHTML(v.name);
 const source='https://github.com/Laubscher/Anelloviruses/tree/' +encodeURIComponent(v.revision)+'/src/db_'+title+'-NA';
 const rep='https://github.com/Laubscher/Anelloviruses/blob/' +encodeURIComponent(v.revision)+'/FASTA/'+title+'_' +escapeHTML(v.repVersion)+'.fasta';
 el('mt').textContent=v.name+' - '+v.version;
 el('summary').innerHTML='<b>'+star +Number(v.r)+' representatives</b><span class="speciesCount">' +Number(v.n)+' accessions - '+nsp+' species</span><span class="revision">' +title+' - ' +escapeHTML(v.version)+'</span>';
 const species=Object.entries(v.species).sort((a,b)=>a[0].localeCompare(b[0],'en',{numeric:true})).map(([name,count])=>escapeHTML(name)+' (' +Number(count)+')').join(' - ');
 const note=v.version==='2026.1' && v.repVersion==='2025.3'
   ? ' This representative set matches the 2026.1 archive by accession and ORF1 sequence.' : '';
 method.innerHTML='<h3>Complete genus tree</h3><p>All ' +Number(v.n)+' accessions from the <a href="'+source+'" target="_blank" rel="noreferrer">'+title+' species folders</a> are included in this tree. Each accession has its own tip, including accessions that share an identical sequence. There are ' +Number(v.unique)+' distinct ORF1 sequences.</p>'+
 '<p>'+species+'</p><p>Stars mark the ' +Number(v.r)+' <a target="_blank" rel="noreferrer" href="'+rep+'">representatives from ' +escapeHTML(v.repVersion)+'</a>. Their color follows the selected trait.'+note+'</p>'+
 '<h3>Tree construction</h3><p>MAFFT '+escapeHTML(v.aligner)+' ('+escapeHTML(v.method)+') aligned the translated ORF1 proteins for this genus. Each aligned amino acid was replaced by its original codon, with three gaps for each protein gap. Terminal stop codons were omitted.</p><p>FastTree '+escapeHTML(v.fasttree)+' used the resulting nucleotide alignment to infer the tree by approximate maximum likelihood under GTR + CAT. The tree is midpoint-rooted for display. Divergence is measured in substitutions per nucleotide site.</p>'+
 '<p>Species labels follow the database at revision <code>'+escapeHTML(v.revision.slice(0,8))+'</code>. Only internal branches with a single species among their descendants take that species color. The initial assignment remains unchanged when filtering. Tree placement alone cannot confirm a species assignment or recombination.</p>'+
 (v.alternatives?'<p>FastTree found better local alternatives for ' +Number(v.alternatives)+' of ' +Number(v.splits)+' tested splits.</p>':'')
}
async function decompress(encoded){
 const packed=Uint8Array.from(atob(encoded),s=>s.charCodeAt(0));
 return new Response(new Blob([packed]).stream().pipeThrough(new DecompressionStream('gzip'))).text()
}
async function unpack(){
 if(!raw)raw=(async()=>{
  if(!window.SCAN_READER)throw new Error('Reader file not found');
  return decompress(window.SCAN_READER)
 })();
 return raw;
}
function controls(loading){
 for(const id of ['reset','about','json','nwk','source','aa','codons','license'])el(id).disabled=loading;
}
function showCatalog(){
 ++serial;current=null;view=null;reader.hidden=true;el('catalogue').hidden=false;
 document.title='SCANellome Database';el('home').setAttribute('aria-pressed','true');el('picker').value='';
 for(const id of ['picker','reset','about','detailInfo','opening'])el(id).hidden=true;
}
async function display(id){
 if(!Object.hasOwn(sets,id))return showCatalog();
 const ticket=++serial;
 current=id;view=sets[id];
 if(el('catalogue'))el('catalogue').hidden=true;
 el('opening').textContent='Opening tree…';el('opening').hidden=false;
 el('home').setAttribute('aria-pressed','false');el('picker').value=id;
 el('picker').hidden=el('reset').hidden=el('about').hidden=false;controls(true);
 document.title=view.json.meta.title+' - SCANellome Database';reader.title=view.json.meta.title+' in Auspice';
 setInfo(view);
 try{
  const [base,comparisons]=await Promise.all([unpack(),changes[id]?decompress(changes[id]):'{}']);
  if(ticket!==serial)return;
  const tree=JSON.stringify(view.json).replaceAll('<','\\u003c');
  markup=base.replace(/(id="auspice-dataset">)[^<]*/,(_,start)=>start+tree)
    .replace(/(id="scan-comparisons">)[^<]*/,(_,start)=>start+comparisons.replaceAll('<','\\u003c'))
    .replace('window.SCAN_NAME="scanellome";',()=> 'window.SCAN_NAME='+JSON.stringify(id)+';')
    .replace('<title>SCANellome Database</title>',()=>'<title>'+escapeHTML(view.json.meta.title)+'</title>');
  const info=JSON.parse(comparisons);
  if(info.columns){
   const [[aa,aaLen],[nt,ntLen]]=info.columns;
   el('comparison-size').textContent='In '+view.name+', at least two sequences have a known state in '+aa+' of '+aaLen+' AA columns and '+nt+' of '+ntLen+' NT columns.';
  }
  reader.hidden=false;reader.srcdoc=markup;
 }catch(e){
  el('opening').textContent='Unable to open this tree. Use a current version of Chrome, Firefox or Edge and check the viewer files.';el('reset').disabled=false
 }
}
reader.addEventListener('load',()=>{
 const doc=reader.contentDocument;
 if(!current||!doc?.getElementById('auspice-dataset')||reader.contentWindow.SCAN_NAME!==current)return;
 source=doc.getElementById('offline-source').textContent;
 el('terms').textContent=doc.getElementById('auspice-licenses').textContent;
 controls(false);el('opening').hidden=true;
});
el('reset').onclick=()=>display(current);
const filename=()=>'SCANellome-'+view.name+'-'+view.version;
el('json').onclick=()=>save(filename()+'.json',JSON.stringify(view.json),'application/json');
el('nwk').onclick=()=>save(filename()+'.nwk',view.newick);
for(const k of ['aa','codons'])el(k).onclick=async()=>{
 const name=filename()+'-ORF1-'+k+'.aligned.fasta';
 save(name,await decompress(view.fasta[k]));
};
el('source').onclick=()=>save('SCANellome-viewer-source.json',JSON.stringify({...JSON.parse(source),outer_html:original,licenses:reader.contentDocument.getElementById('auspice-licenses').textContent},null,2),'application/json');
function route(){
 for(const dialog of document.querySelectorAll('dialog[open]'))dialog.close();
 if(local){const key=location.hash.slice(1).toLowerCase();if(Object.hasOwn(sets,key))display(key);else showCatalog()}
 else if(catalog)showCatalog();else display(initial)
}
if(local)addEventListener('hashchange',route);
route();
