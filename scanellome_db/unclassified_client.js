'use strict';
const unclassified = (() => {
 const schema='scanellome-unclassified-v1', repository='Laubscher/Anelloviruses';
 const workflow='https://github.com/'+repository+'/actions/workflows/unclassified.yml';
 const actions={save:'Update classification or metadata',defer:'Defer review',exclude:'Exclude',restore:'Restore',undo:'Undo last decision'};
 const metadata={name:'Virus name',host:'Host',isolate:'Isolate',country:'Country',date:'Collection date'};
 const uuid=/^[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}$/;
 const id=/^[A-Za-z][A-Za-z0-9_-]{0,95}$/;
 const clean=x=>String(x??'').trim();
 const unique=items=>[...new Set(items.filter(Boolean))].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
 function check(ok,msg){if(!ok)throw new Error(msg)}
 const label=x=>clean(x).replaceAll('_',' ');
 function value(row){
  const v=row.current||{};
  const custom={};
  for(const key of Object.keys(metadata))if(v.metadata?.[key])custom[key]=v.metadata[key];
  return {genus:v.genus||'',group:v.group||'',species:v.species||'',metadata:custom,note:v.note||'',
          provisional_genus:!!v.provisional_genus,provisional_species:!!v.provisional_species};
 }
 function original(row,key){return row.original?.[key]??(key==='name'?row.study?.study_label:row[key])??''}
 function info(row,key){return row.current?.metadata?.[key]||original(row,key)}
 function publication(row){return row.study?.doi||row.study?.title||row.study?.study_label||''}
 function speciesNotice(row){
  const c=row.current||{};
  if(c.species||!['open','deferred'].includes(c.status))return '';
  const review=row.species_review;
  if(review)return ({
   multiple_species:'Multiple species matches - manual review required',
   single_species:'One species match - awaiting validation',
   exactly_69:'Best match exactly 69% - review required',
   no_hit:'No match above 69%'
  })[review.status]||'Species comparison incomplete';
  return row.genus_hint?.species_refresh_pending||row.genus_hint?.identity_refresh_pending&&!row.identities?.length?'Species reassessment pending':'';
 }
 function flags(row){
  const f=[...(row.flags||[])];
  if(row.length<1800)f.push('Short');
  if(row.study?.partial==='1'&&!f.includes('Reported partial ORF1'))f.push('Partial');
  if(row.duplicates?.length)f.push('Duplicate');
  if(row.genus_hint?.method==='conflict')f.push('Conflict');
  if(row.recombination?.status==='signal')f.push('Recombination signal');
  if(row.recombination?.status==='incomplete')f.push('Recombination screen incomplete');
  return unique(f.map(label));
 }
 function prepare(row){
  const c=row.current||{},h=row.genus_hint||{},s=row.study||{};
  const terms=[row.version,row.accession,row.sample_type,c.genus,c.group,c.species,c.note,h.genus,h.group,s.title,s.doi,s.study_label,s.reported_genus,s.publication,
    speciesNotice(row),row.species_review?.status,...(row.species_review?.hits||[]).flatMap(v=>[v.species,v.reference]),
    row.review_reason,...(row.recombination?.species||[]),
    ...Object.keys(metadata).flatMap(k=>[info(row,k),original(row,k)]),...flags(row)];
  return {row,accession:row.accession,status:c.status||'open',classification:c.genus||h.genus||s.reported_genus||'',
    genus:unique([c.genus,h.genus,s.reported_genus]),host:label(info(row,'host')),study:publication(row),length:row.length,
    flags:flags(row),search:terms.join(' ').toLowerCase().replaceAll('_',' ')};
 }
 function filter(records,f,sort,descending){
  const terms=clean(f.search).toLowerCase().replaceAll('_',' ').split(/\s+/);
  const rows=records.filter(x=>
    (!f.status||f.status==='all'||f.status===x.status)&&terms.every(k=>x.search.includes(k))&&
    (!f.host||x.host===f.host)&&(!f.genus||(f.genus==='-'?!x.genus.length:x.genus.includes(f.genus)))&&
    (!f.quality||(f.quality==='-'?!x.flags.length:x.flags.includes(f.quality)))&&
    (!f.study||x.study===f.study)&&(!f.lengthFilter||((x.length<1800)===(f.lengthFilter==='short'))));
  const cmp=(a,b)=>typeof a==='number'?a-b:clean(a).localeCompare(clean(b),'en',{numeric:true,sensitivity:'base'});
  return rows.sort((a,b)=>(descending?-1:1)*cmp(a[sort],b[sort])||cmp(a.accession,b.accession)).map(x=>x.row);
 }
 function describe(v){
  if(!v)return 'Unassigned';
  return [(v.genus||'')+(v.provisional_genus?' (provisional)':''),v.group?'group '+v.group:'',
          (v.species||'')+(v.provisional_species?' (provisional)':'')].filter(Boolean).join(' / ')||'Unassigned';
 }
 function decision(row,edit){
  const c=row.current;
  if(!edit)return c;
  if(edit.action==='undo')return row.history.at(-1).before;
  if(edit.action==='exclude'||edit.action==='defer')return {...c,status:edit.action==='defer'?'deferred':'excluded'};
  const v=edit.action==='restore'?c:edit.value;
  if(edit.keep_projection)return {...v,auto_projection:true,status:'open'};
  return {...v,status:v.genus&&v.species?'resolved':'open'};
 }
 function predicted(row){
  const h=row.genus_hint||{};
  return row.current?.auto_projection&&h.candidate&&h.candidate===h.genus&&['clade','clade_and_study'].includes(h.method)?h.genus:'';
 }
 function retain(row,v){
  return !!(predicted(row)&&!v.genus&&!v.group&&!v.species);
 }
 function destination(context,row,edit){
  const v=decision(row,edit),hint=row.genus_hint||{};
  if(['excluded','deferred'].includes(v.status))return 'No candidate tree';
  if(v.auto_projection||(!edit&&!row.history?.length)){
   if(['clade','clade_and_study'].includes(hint.method)&&hint.candidate===hint.genus&&context.catalogue.includes(hint.candidate))
    return hint.candidate+' candidate tree (provisional)';
   return 'No candidate tree';
  }
  if(!v.genus)return 'No candidate tree';
  if(context.catalogue.includes(v.genus))return v.genus+' candidate tree';
  return v.genus+(context.genera.includes(v.genus)?' external FASTA':' provisional FASTA');
 }
 function impact(context,row,edit){
  const old=destination(context,row),next=destination(context,row,edit);
  const inTree=t=>t!=='No candidate tree'&&t.includes(' candidate tree');
  const removal=inTree(old)&&!inTree(next);
  return {text:old===next?old+' (unchanged)':old+' → '+next,removal};
 }
 function cell(v){
  let text=clean(v).replace(/[\t\n\r]+/g,' ');
  if(/^[=+@-]/.test(text))text="'"+text;
  return text.includes('"')?'"'+text.replaceAll('"','""')+'"':text;
 }
 function download(rows,type){
  if(type!=='meta'){
   const missing=rows.filter(r=>!r[type]);
   check(!missing.length,'No '+type.toUpperCase()+' sequence for '+missing.map(r=>r.accession).join(', ')+'. Select records with available sequences.');
   return rows.map(r=>'>'+r.version+' ORF1 '+type.toUpperCase()+'\n'+r[type].match(/.{1,80}/g).join('\n')+'\n').join('');
  }
  const keys=Object.keys(metadata);
  const t=[['accession','version','status','genus','group','species','provisional_genus','provisional_species',...keys,
     ...keys.map(k=>'original_'+k),'sample_type','orf1_nt','reported_genus','predicted_genus','predicted_group','method','study_label','doi','flags','duplicates','note']];
  for(const r of rows){
   const c=value(r), h=r.genus_hint||{},s=r.study||{};
   t.push([r.accession,r.version,r.current.status,c.genus,c.group,c.species,c.provisional_genus,c.provisional_species,
      ...keys.map(k=>info(r,k)),...keys.map(k=>original(r,k)),r.sample_type,r.length,s.reported_genus,h.genus,h.group,h.method,
      s.study_label,s.doi,flags(r).join('|'),(r.duplicates||[]).join('|'),c.note]);
  }
  return t.map(line=>line.map(cell).join('\t')).join('\n')+'\n';
 }
 function validEdit(edit,row,context){
  check(row&&edit.accession===row.accession&&edit.token===row.token&&/^[0-9a-f]{64}$/.test(row.token),
    'Record '+edit.accession+' changed since this draft was created. Review it again.');
  check(Object.hasOwn(actions,edit.action),'Unknown decision.');
  check(!row.flags?.includes('Protected accession'),edit.accession+' is protected and cannot be changed.');
  if(edit.action==='undo')check(row.history?.length,'No previous decision to undo.');
  else if(edit.action==='restore')check(['excluded','deferred'].includes(row.current.status),'Only excluded or deferred records can be restored.');
  else check(row.current.status!=='excluded','Restore the excluded record before changing it.');
  check(typeof edit.reason==='string'&&edit.reason.trim()&&edit.reason.length<=1000,'Enter a reason of up to 1,000 characters.');
  const v=edit.value;
  if('keep_projection' in edit)check(edit.action==='save'&&edit.keep_projection===true&&retain(row,v),
   'A provisional placement can only be kept when editing metadata or notes.');
  if(edit.action!=='save'){check(!v,'Only an update can include fields.');return}
  for(const key of ['genus','group','species'])check(typeof v[key]==='string'&&(!v[key]||id.test(v[key])),
    'The '+key+' must start with a letter and use up to 96 letters, numbers, underscores or hyphens.');
  check((!v.provisional_species||v.species)&&(!v.provisional_genus||v.genus),'Enter a name for each provisional rank.');
  check(typeof v.note==='string'&&v.note.length<=1000,'The note may contain up to 1,000 characters.');
  for(const [k,s] of Object.entries(v.metadata))check(Object.hasOwn(metadata,k)&&typeof s==='string'&&s.length<=200,'Check your metadata changes.');
  if(!context)return;
  const names=context.species||{},g=v.genus,sp=v.species;
  const known=Object.values(names).some(items=>items.includes(sp));
  if(g)check(v.provisional_genus?![...context.genera,'Unclassified'].some(x=>x.toLowerCase()===g.toLowerCase()):context.genera.includes(g),
    'Use a listed genus or a distinct name marked provisional.');
  if(sp&&row.review_reason==='multiple_species'){
   const screen=row.recombination;
   check(['signal','no_signal'].includes(screen?.status),'Complete 3SEQ before assigning a species.');
   check(!v.provisional_species&&screen.species.some(x=>x.replace('-','_').replace(/[%&]/g,'/')===sp),
    'Choose a species from the current screen.');
  }
  if(sp)check(v.provisional_species?!known&&sp.toLowerCase()!=='unclassified':g?Object.hasOwn(names,g)&&names[g].includes(sp):known,
    'Choose a species from the selected genus or a new provisional name.');
  if(v.group&&Object.hasOwn(context.groups||{},g))check(context.groups[g].includes(v.group)||(g!=='Alphatorquevirus'&&/^(?:[A-Z]|NA)$/.test(v.group)),
    'Select a valid group for '+g+'.');
  if(context.genera.includes(g)&&!context.catalogue.includes(g)){
   check(!row.flags?.some(x=>['Reported partial ORF1','Internal or possible stop','Missing terminal stop','Ambiguous translation'].includes(x)),
    edit.accession+' requires a complete ORF1 for an external genus.');
  }
 }
 function proposal(context,byAcc,edits,requestId){
  check(uuid.test(requestId)&&/^[a-f0-9]{40}$/.test(context.revision),'This page is missing its release revision.');
  check(edits.size>0&&edits.size<=200,'Select 1 to 200 decisions.');
  for(const [acc,edit] of edits)validEdit(edit,byAcc.get(acc),context);
  const proposed=new Map();
  for(const [acc,row] of byAcc){
   const v=decision(row,edits.get(acc));
   if(v.provisional_species&&v.genus&&v.status!=='excluded'){
    check(!proposed.has(v.species)||proposed.get(v.species)===v.genus,'A provisional species cannot belong to two genera.');
    proposed.set(v.species,v.genus);
   }
  }
  return {schema,request_id:requestId,revision:context.revision,release:context.release,
    edits:[...edits.values()].sort((a,b)=>a.accession.localeCompare(b.accession,'en'))};
 }
 async function submit(payload,auth,request=globalThis.fetch.bind(globalThis)){
  const credential=auth?.credential(),actor=auth?.account();
  check(actor&&credential,'Connect GitHub to save your decisions.');
  check(payload.schema===schema&&uuid.test(payload.request_id),'Invalid request ID.');
  const file='.github/requests/unclassified/'+payload.request_id+'.json';
  const url='https://api.github.com/repos/'+repository+'/contents/'+file;
  const bytes=new TextEncoder().encode(JSON.stringify(payload,null,2)+'\n');
  check(bytes.length<=1024*1024,'This request is too large. Save a smaller batch.');
  let binary='';for(const byte of bytes)binary+=String.fromCharCode(byte);
  const content=btoa(binary);
  async function call(body){
   check(credential===auth.credential()&&actor===auth.account(),'The GitHub session changed. Reconnect before saving.');
   const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);
   try{
    const response=await request(url+(body?'':'?ref=dev'),{
     ...(body?{method:'PUT',body:JSON.stringify(body)}:{}),
     headers:{Accept:'application/vnd.github+json','X-GitHub-Api-Version':'2026-03-10',Authorization:'Bearer '+credential,
       ...(body?{'Content-Type':'application/json'}:{})},
     credentials:'omit',redirect:'error',cache:'no-store',referrerPolicy:'no-referrer',signal:controller.signal});
    if(response.status===404&&!body)return null;
    if(response.status===401){auth.disconnect();throw new Error('GitHub session expired. Reconnect to save.')}
    if(response.status===403)throw new Error('GitHub refused access. Check Contents write permission and branch rules.');
    check(response.ok,'GitHub returned HTTP '+response.status+'. Your drafts are preserved. Retry to check this request.');
    return await response.json();
   }catch(e){
    if(e.name==='AbortError'||e instanceof TypeError||e instanceof SyntaxError)throw new Error('GitHub could not confirm this request. Retry to check the same request ID.');
    throw e;
   }finally{clearTimeout(timer)}
  }
  const prior=await call();
  if(prior){
   check(prior.type==='file'&&prior.encoding==='base64'&&prior.content?.replace(/\s/g,'')===content,
      'A different request already has this ID. Check its history before continuing.');
   return 'https://github.com/'+repository+'/blob/dev/'+file;
  }
  const saved=await call({message:'~ review '+payload.edits.length+' Unclassified record(s)',branch:'dev',content});
  check(/^[a-f0-9]{40}$/.test(saved?.commit?.sha),'GitHub did not confirm the commit. Retry to check this request.');
  return 'https://github.com/'+repository+'/commit/'+saved.commit.sha;
 }
 return {actions,metadata,workflow,predicted,retain,clean,unique,label,info,original,value,flags,speciesNotice,describe,decision,destination,impact,prepare,filter,download,check,validEdit,proposal,submit,uuid};
})();

if(typeof document!=='undefined') (()=>{
 const $=id=>document.getElementById(id), api=unclassified;
 const {rows,context,colors}=JSON.parse($('config').textContent);
 const byAcc=new Map(rows.map(r=>[r.accession,r])),records=rows.map(api.prepare);
 const auth=context.preview?null:mountGitHubAuth({el:$,publicPage:true});
 const {clean,unique,value,flags,info,original,describe,check}=api;
 const upper=s=>s.charAt(0).toUpperCase()+s.slice(1);
 function node(tag,text,cls){
  const el=document.createElement(tag);
  if(cls)el.className=cls;
  if(text!==undefined)el.textContent=text;
  return el;
 }
 function add(el,tag,text,cls){const child=node(tag,text,cls);el.append(child);return child}
 function button(el,title,fn,cls='link'){
  const b=add(el,'button',title,cls);b.type='button';b.onclick=fn;return b;
 }
 function link(el,url,label){
  const a=add(el,'a',label);
  a.href=url;a.target='_blank';a.rel='noopener noreferrer';return a;
 }
 function write(id,value){$(id).textContent=value}
 const statusText=(id,text,error=false)=>{$(id).classList.toggle('error',error);write(id,text)};
 const notice=(text,error=false)=>statusText('notice',text,error);
 const badge=(el,label,kind)=>add(el,'span',label,'tag '+kind);
 const sum=(n,noun)=>n.toLocaleString('en')+' '+noun+(n===1?'':'s');
 function show(id){if(!$(id).open)$(id).showModal()}
 for(const b of document.querySelectorAll('[data-close]'))b.onclick=()=>b.closest('dialog').close();
 function field(el,key,val){const box=add(el,'div');add(box,'dt',key);return add(box,'dd',clean(val)||'—')}
 function section(el,title){const box=add(el,'section',undefined,'section');add(box,'h3',title);return box}
 function warnStorage(){write('storage','Browser storage is unavailable. Export a copy before leaving this page.')}
 const store='scanellome:unclassified:'+(context.preview?'demo:':'dev:')+context.release;
 function read(key,fallback){try{return JSON.parse(localStorage.getItem(store+key))??fallback}catch{return fallback}}
 function persist(key,data){try{localStorage.setItem(store+key,JSON.stringify(data))}catch{warnStorage()}}
 const search=new URLSearchParams(location.search),target=search.get('accession')||location.hash.slice(1);
 const embedded=search.get('embedded')==='1'&&byAcc.has(target);
 const scope=embedded?{tab:'all',filters:{genus:byAcc.get(target).current.genus||api.predicted(byAcc.get(target))||''}}:read(':view',{}),selection=new Set((Array.isArray(scope.selected)?scope.selected:[]).filter(k=>byAcc.has(k)));
 const drafts=new Map(),pending=new Map(),sent=read(':submitted',[]);
 const receipt=id=>context.receipts?.[id];
 let stale=[],requestId=read(':request',null),busy=false;
 const fresh=()=>{requestId=crypto.randomUUID();persist(':request',requestId)};
 const saveDrafts=()=>persist(':drafts',[...drafts.values(),...stale]);
 const activeActions=new Set(['applied','failed']);
 const requests=Array.isArray(sent)?sent.filter(s=>s&&api.uuid.test(s.request_id)&&Array.isArray(s.edits)):[];
 for(const s of requests){
  if(!activeActions.has(receipt(s.request_id)?.status))for(const edit of s.edits)pending.set(edit.accession,s.request_id);
 }
 const savedDrafts=read(':drafts',[]);
 for(const edit of Array.isArray(savedDrafts)?savedDrafts:[]){
  if(!edit?.accession)continue;
  try{api.validEdit(edit,byAcc.get(edit.accession),context);drafts.set(edit.accession,edit)}
  catch{stale.push(edit)}
 }
 if(!api.uuid.test(requestId))fresh();
 function download(name,body,mime){
  const url=URL.createObjectURL(new Blob([body],{type:mime+';charset=utf-8'})),a=node('a');
  a.download=name;a.href=url;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),2000);
 }
 function downloadBox(items){
  if(!items.length)return;
  write('downloadSummary',sum(items.length,'record')+'. Downloads use saved values. Drafts are available separately.');
  for(const key of ['nt','aa','meta']){
   const available=key==='meta'?items:items.filter(r=>r[key]);
   $(key).disabled=!available.length;
   write(key,({nt:'ORF1 NT',aa:'ORF1 AA',meta:'Metadata TSV'})[key]+' ('+available.length+')');
   $(key).onclick=()=>{
    const prefix=(available.length===1?available[0].accession:'Unclassified')+'_'+key;
    download(prefix+(key==='meta'?'.tsv':'.fasta'),api.download(available,key),key==='meta'?'text/tab-separated-values':'text/plain');
   };
  }
  show('downloadBox');
 }
 const columns={accession:'Accession',status:'Status',classification:'Genus / species',host:'Host',length:'Length (nt)',flags:'Quality',study:'Study'};
 const pageSize=50,tabNames=['open','deferred','resolved','excluded','all'];
 const filters=['search','genus','host','quality','lengthFilter','study'];
 let tab=tabNames.includes(scope.tab)?scope.tab:'open',sort=Object.hasOwn(columns,scope.sort)?scope.sort:'accession',
     reverse=!!scope.reverse,page=Number.isInteger(scope.page)?scope.page:0,filtered=[],record=null,recordTab='Overview';
 function saveView(){
  if(embedded)return;
  persist(':view',{tab,sort,reverse,page,filters:Object.fromEntries(filters.map(k=>[k,$(k).value])),
   selected:[...selection],x:$('results').scrollLeft,y:$('results').scrollTop,scroll:window.scrollY});
 }
 addEventListener('pagehide',saveView);
 function options(key,title,items,extra=''){
  const select=$(key);select.add(new Option(title,''));
  if(extra)select.add(new Option(extra,'-'));
  for(const val of unique(items))select.add(new Option(val,val));
 }
 options('genus','All genera',records.flatMap(x=>x.genus),'No genus');
 options('host','All hosts',records.map(x=>x.host));
 options('quality','All quality flags',records.flatMap(x=>x.flags),'No flags');
 options('study','All publications',records.map(x=>x.study));
 for(const id of filters){
  const control=$(id);
  if(scope.filters?.[id]!==undefined){control.value=scope.filters[id];if(!control.value)control.value=''}
  control.addEventListener(id==='search'?'input':'change',()=>render(true));
 }
 $('reset').onclick=()=>{for(const id of filters)$(id).value='';render(true)};
 for(const status of tabNames){
  const count=status==='all'?rows.length:records.filter(x=>x.status===status).length;
  const b=button($('tabs'),upper(status),()=>{tab=status;render(true)},'');
  b.dataset.status=status;add(b,'span',count,'counter');
 }
 for(const [key,title] of Object.entries(columns)){
  const th=add($('columns'),'th');th.scope='col';th.dataset.key=key;
  $('sortColumn').add(new Option(title,key));
  if(key==='length')th.className='right';
  button(th,title,()=>{reverse=sort===key?!reverse:false;sort=key;render(true)},'');
 }
 $('sortColumn').onchange=()=>{sort=$('sortColumn').value;reverse=false;render(true)};
 $('sortDirection').onclick=()=>{reverse=!reverse;render(true)};
 function selected(){return [...selection].map(k=>byAcc.get(k)).filter(Boolean)}
 function toolbar(){
  const n=filtered.filter(r=>selection.has(r.accession)).length;
  $('selectAll').checked=n>0&&n===filtered.length;
  $('selectAll').indeterminate=!!n&&n<filtered.length;
  $('selectAll').disabled=!filtered.length;
  write('selectionInfo',selection.size?selection.size+' selected'+(n!==selection.size?' ('+(selection.size-n)+' hidden by filters)':''):sum(filtered.length,'record'));
  $('clearSelection').hidden=!selection.size;
  $('bulk').disabled=!selection.size||busy;
  $('download').disabled=!selection.size&&!filtered.length;
  write('download',selection.size?'Download selected':'Download filtered');
  write('draftCount',drafts.size+stale.length);
  $('preview').disabled=busy||(!drafts.size&&!stale.length);
  saveView();
 }
 $('clearSelection').onclick=()=>{selection.clear();render()};
 $('selectAll').onchange=()=>{for(const r of filtered)selection[$('selectAll').checked?'add':'delete'](r.accession);render()};
 $('download').onclick=()=>downloadBox(selection.size?selected():filtered);
 $('bulk').onclick=()=>editor(selected());
 $('prevPage').onclick=()=>{page--;render();$('results').scrollTop=0};
 $('nextPage').onclick=()=>{page++;render();$('results').scrollTop=0};
 function genusName(el,g){
  const tag=add(el,'span',undefined,'genus');
  const dot=add(tag,'i');dot.style.backgroundColor=colors[g]||colors.Anellovirus;
  tag.append(g);
 }
 function doi(el,r){
  const d=r.study?.doi;
  if(!d)return false;
  const a=link(el,'https://doi.org/'+encodeURIComponent(d).replaceAll('%2F','/'),r.study.study_label||d);
  a.title=d;return true;
 }
 function render(reset=false){
  if(reset){page=0;$('results').scrollTop=0}
  const f={status:tab};for(const key of filters)f[key]=$(key).value;
  filtered=api.filter(records,f,sort,reverse);
  $('sortColumn').value=sort;
  write('sortDirection',reverse?'↓':'↑');
  for(const b of $('tabs').children)b.setAttribute('aria-pressed',b.dataset.status===tab);
  for(const th of $('columns').querySelectorAll('[data-key]'))th.setAttribute('aria-sort',th.dataset.key===sort?(reverse?'descending':'ascending'):'none');
  const pages=Math.max(1,Math.ceil(filtered.length/pageSize));
  page=Math.max(0,Math.min(pages-1,page));
  const frag=document.createDocumentFragment();
  for(const r of filtered.slice(page*pageSize,(page+1)*pageSize)){
   const tr=add(frag,'tr'),a=r.accession,c=r.current||{},h=r.genus_hint||{};
   const td=key=>{const el=add(tr,'td');el.dataset.field=key;el.dataset.label=columns[key];return el};
   const cb=add(add(tr,'td'),'input');cb.type='checkbox';cb.checked=selection.has(a);cb.setAttribute('aria-label','Select '+a);
   tr.classList.toggle('active',cb.checked);
   cb.onchange=()=>{selection[cb.checked?'add':'delete'](a);tr.classList.toggle('active',cb.checked);toolbar()};
   const acc=td('accession');button(acc,r.version||a,()=>details(r));acc.title='View record';
   const state=td('status');badge(state,upper(c.status||'open'),c.status||'open');
   if(drafts.has(a))badge(state,'Draft','draft');
   if(pending.has(a))badge(state,'Submitted','submitted');
   const cls=td('classification'),g=c.genus||h.genus||r.study?.reported_genus;
   if(g)genusName(cls,g);else cls.textContent='Unassigned';
   const source=c.genus?(c.provisional_genus?'Provisional':'Curated'):h.genus?'Predicted':g?'Reported':'';
   const group=c.group||(!r.history?.length||c.auto_projection?h.group:'');
   const second=[source,group&&group!=='NA'?'Group '+group:'',c.species,c.provisional_species?'Provisional species':''].filter(Boolean).join(' / ');
   if(second)add(cls,'small',second);
   const notice=api.speciesNotice(r);
   if(notice)add(cls,'small',notice);
   const host=td('host');add(host,'i',api.label(info(r,'host'))||'—');if(info(r,'country'))add(host,'small',info(r,'country'));
   if(r.sample_type)add(host,'small',r.sample_type);
   const length=td('length');length.textContent=r.length.toLocaleString('en');length.className='right';
   const q=td('flags'),checks=flags(r);
   if(checks.length){add(q,'span',checks[0]+(checks.length>1?' +'+(checks.length-1):''),'tag warning');q.title=checks.join(', ')}
   else q.textContent='—';
   const study=td('study');if(!doi(study,r))study.textContent=r.study?.study_label||'—';
  }
  $('list').replaceChildren(frag);$('empty').hidden=!!filtered.length;
  write('shown',(filtered.length?(page*pageSize+1)+'–'+Math.min((page+1)*pageSize,filtered.length):'0')+' of '+filtered.length+' shown');
  $('prevPage').disabled=page===0;$('nextPage').disabled=page===pages-1;
  toolbar();
 }
 const ncbi=(el,id)=>link(el,'https://www.ncbi.nlm.nih.gov/nuccore/'+encodeURIComponent(id),id);
 function showChange(box,before,after){
  if(!after)return;
  if(before?.status!==after.status&&after.status)add(box,'p',upper(before?.status||'open')+' → '+upper(after.status));
  if(describe(before)!==describe(after))add(box,'p',describe(before)+' → '+describe(after));
  for(const [key,title] of Object.entries(api.metadata)){
   const b=before?.metadata?.[key],a=after.metadata?.[key];
   if(b!==a)add(box,'p',title+' - '+(b||'Original')+' → '+(a||'Original'));
  }
  if((before?.note||'')!==(after.note||''))add(box,'p','Note - '+(before?.note||'—')+' → '+(after.note||'—'));
 }
 function history(el,only=null){
  el.replaceChildren();
  const journal=(only?[only]:rows).flatMap(r=>(r.history||[]).map(event=>({event,r})));
  const requestIds=new Set(journal.map(({event})=>event.request_id));
  for(const s of [...requests].reverse()){
   const edits=s.edits.filter(e=>!only||only.accession===e.accession);
   if(!edits.length||requestIds.has(s.request_id))continue;
   const item=add(el,'div',undefined,'item'),status=receipt(s.request_id)?.status||'submitted';
   badge(item,upper(status),status==='failed'?'error':status);
   add(item,'strong',' '+edits.map(e=>e.accession).join(', '));
   add(item,'small',s.request_id);
   if(status==='failed'){
    add(item,'p',receipt(s.request_id)?.error||'Review the request in GitHub Actions.','error');
    button(item,'Recover as drafts',()=>{
     const editable=edits.filter(e=>byAcc.has(e.accession)&&!pending.has(e.accession)&&!drafts.has(e.accession));
     if(!editable.length)return;
     for(const edit of editable){
      if(edit.token===byAcc.get(edit.accession).token)drafts.set(edit.accession,edit);
      else if(!stale.some(e=>e.accession===edit.accession))stale.push(edit);
     }
     fresh();saveDrafts();render();$('history').close();$('record').close();preview();
    });
   }
   link(add(item,'div'),api.workflow,'Check GitHub Actions');
  }
  for(const {event:e,r} of journal.sort((a,b)=>clean(b.event.date).localeCompare(clean(a.event.date)))){
   const item=add(el,'div',undefined,'item'),top=add(item,'div',undefined,'row');
   badge(top,'Applied','applied');add(top,'strong',r.accession);
   add(top,'small',[e.actor,e.date].filter(Boolean).join(' - '));
   showChange(item,e.before,e.after);add(item,'p',e.reason);
   if(api.uuid.test(e.request_id))link(item,'https://github.com/Laubscher/Anelloviruses/blob/dev/.github/requests/unclassified/'+e.request_id+'.json',e.request_id);
  }
  if(!el.children.length)add(el,'p','No recorded decisions yet.');
 }
 $('activity').onclick=()=>{history($('historyBody'));show('history')};
 function recordedReview(body,r){
  if(!r.review_reason)return;
  const saved=section(body,'Recorded review reason'),screen=r.recombination;
  add(saved,'p',({multiple_species:'Multiple species',exactly_69:'Exactly 69% NT identity'})[r.review_reason]||api.label(r.review_reason));
  if(screen){
   const outcome={signal:'Signal detected',no_signal:'No signal detected',incomplete:'Incomplete'};
   add(saved,'p','Recombination screen - '+outcome[screen.status]);
   add(saved,'p',screen.species.map(api.label).join(' / '));
  }
 }
 function speciesEvidence(body,r){
  const review=r.species_review,notice=api.speciesNotice(r);
  if(!notice)return;
  const box=section(body,'Species comparison');
  badge(box,notice,'warning');
  if(!review)return;
  add(box,'p',review.genus+' - '+review.compared.toLocaleString('en')+' of '+review.total.toLocaleString('en')+' eligible named references in the candidate tree compared.');
  add(box,'p',review.status==='incomplete'?'Missing comparisons may change this result.':'A match requires more than 69% NT identity. Species assignments require validation.');
  for(const hit of review.hits){
   const item=add(box,'div',undefined,'item');
   add(item,'em',api.label(hit.species));
   const line=add(item,'div',undefined,'row');
   ncbi(line,hit.reference);
   add(line,'strong',hit.identity.toFixed(2)+'% NT');
   add(line,'span',hit.above+' of '+hit.total+' references above 69%');
  }
  add(box,'small','Method - '+review.method);
 }
 function details(r,keep=false){
  if(!r)return;
  record=r;if(!keep)recordTab='Overview';
  const body=$('recordBody'),index=filtered.indexOf(r),current=r.current||{},h=r.genus_hint||{};
  write('position',index<0?'Record':(index+1)+' of '+filtered.length);write('recordTitle',r.version||r.accession);
  $('prev').disabled=index<=0;$('next').disabled=index<0||index+1>=filtered.length;
  $('prev').onclick=()=>details(filtered[index-1],true);$('next').onclick=()=>details(filtered[index+1],true);
  $('recordDownload').onclick=()=>downloadBox([r]);$('recordEdit').onclick=()=>editor([r]);
  $('recordReview').hidden=!drafts.size&&!stale.length;
  $('recordReview').onclick=()=>{$('record').close();preview()};
  $('recordEdit').disabled=pending.has(r.accession)||!r.token||r.flags?.includes('Protected accession');
  write('recordEdit',pending.has(r.accession)?'Submitted':drafts.has(r.accession)?'Edit draft':'Edit decision');
  body.replaceChildren();body.scrollTop=0;
  $('recordTabs').replaceChildren();
  for(const t of ['Overview','Evidence','NT','AA','History']){
   const b=button($('recordTabs'),t,()=>{recordTab=t;details(r,true)},'');
   b.setAttribute('aria-pressed',t===recordTab);
  }
  if(recordTab==='Overview'){
   const state=add(body,'div',undefined,'section stack');
   const top=add(state,'div',undefined,'row');badge(top,upper(current.status||'open'),current.status||'open');
   if(drafts.has(r.accession))badge(top,'Draft','draft');
   if(pending.has(r.accession))badge(top,'Submitted','submitted');
   ncbi(top,r.version||r.accession);doi(top,r);
   if(typeof r.tree==='string'&&/^(?:\.\/)?[a-zA-Z0-9_-]+\.html(?:[?#][a-zA-Z0-9._%=&-]*)?$/.test(r.tree)){
    link(top,context.preview?'https://laubscher.github.io/Anelloviruses/candidates/'+r.tree:r.tree,'Open candidate tree');
   }
   const fields=add(state,'dl');
   field(fields,'Saved classification',describe(current));field(fields,'ORF1 length',r.length.toLocaleString('en')+' nt');
   field(fields,'Current destination',api.destination(context,r));
   if(r.study)field(fields,'Study designation',[r.study.study_label,r.study.reported_genus].filter(Boolean).join(' / '));
   if(current.note)field(fields,'Curation note',current.note);
   if(r.placement)add(state,'div',r.placement,'strip');
   const notice=api.speciesNotice(r);
   if(notice)field(fields,'Species comparison',notice);
   const meta=add(section(body,'Sample and source'),'dl');
   if(r.sample_type)field(meta,'Sample type',r.sample_type);
   for(const [key,title] of Object.entries(api.metadata)){
    const dd=field(meta,title,info(r,key));
    if(info(r,key)!==original(r,key))add(dd,'small','Original - '+(original(r,key)||'—'));
   }
   const qc=section(body,'Quality and duplicates');
   const f=flags(r);
   if(f.length){const line=add(qc,'div',undefined,'row');for(const flag of f)badge(line,flag,'warning')}
   else add(qc,'p','No quality flags reported.');
   if(r.duplicates?.length){
    const d=add(qc,'div',undefined,'row');add(d,'span','Identical ORF1');
    for(const a of r.duplicates)if(byAcc.has(a))button(d,a,()=>details(byAcc.get(a)));else ncbi(d,a);
   }
  }else if(recordTab==='Evidence'){
   speciesEvidence(body,r);
   recordedReview(body,r);
   const study=section(body,'Publication and prediction');
   if(!doi(study,r))add(study,'p','No linked study.');
   if(r.study?.reported_genus)add(study,'p','Reported genus - '+r.study.reported_genus);
   if(r.study?.genbank_orf1_nt)add(study,'p','GenBank ORF1 - '+r.study.genbank_orf1_nt+' nt'+(r.study.partial==='1'?' (partial)':''));
   add(study,'p',r.placement||'No genus prediction available.','strip');
   for(const k of ['nt','aa']){
    const pred=h[k];if(!pred)continue;
    const block=section(body,k.toUpperCase()+' guide');
    add(block,'p',typeof pred==='string'?pred:[pred.genus,pred.group==='NA'?'group unresolved':pred.group?'group '+pred.group:'',pred.reason].filter(Boolean).join(' / ')||'Unresolved');
    const reference=(box,key)=>{
     ncbi(box,key);
     const species=r.identities?.find(v=>v.reference===key)?.species;
     if(species)add(box,'em',' '+species);
    };
    if(pred.nearest){
     const near=add(block,'p','Nearest reference - ');reference(near,pred.nearest);
     if(pred.distance!=null)near.append(' - Tree distance '+pred.distance);
    }
    const refs=add(block,'div',undefined,'row');
    for(const key of pred.anchors||[])reference(add(refs,'span'),key);
   }
   const ids=section(body,'Genus guide - Pairwise nucleotide identity (ORF1)');
   if(!r.identities?.length&&h.identity_refresh_pending)add(ids,'p','Comparisons from an older method are hidden.');
   else{
    if(r.identities?.length)add(ids,'p','These references guide genus placement only. They do not validate a species assignment.','strip');
    orf1Evidence.list(ids,r);
   }
  }else if(recordTab==='History')history(body,r);
  else{
   const seq=r[recordTab.toLowerCase()];
   if(!seq)add(body,'p','Sequence unavailable.');
   else{
    const head=add(body,'div',undefined,'row between');
    add(head,'strong','ORF1 - '+seq.length.toLocaleString('en')+' '+recordTab.toLowerCase());
    button(head,'Copy sequence',async()=>{
     try{await navigator.clipboard.writeText(seq);write('copyStatus','Sequence copied.')}
     catch{write('copyStatus','Select the sequence to copy it manually.')}
    },'compact');
    add(body,'p').id='copyStatus';add(body,'pre',seq,'sequence');
   }
  }
  show('record');
 }
 $('record').onkeydown=e=>{
  if(e.key==='ArrowLeft'&&!$('prev').disabled)$('prev').click();
  if(e.key==='ArrowRight'&&!$('next').disabled)$('next').click();
 };
 let editing=[],touched=new Set();
 function dataList(id,items){$(id).replaceChildren(...unique(items).map(x=>new Option(x,x)))}
 const supplied=()=>[...rows.map(r=>r.current),...[...drafts.values()].map(d=>d.value)].filter(Boolean);
 function refreshNames(){
  const genus=clean($('newGenus').value);
  dataList('knownGroups',Object.hasOwn(context.groups||{},genus)?context.groups[genus]:[]);
  const species=genus?context.species?.[genus]:Object.values(context.species||{}).flat();
  dataList('knownSpecies',[...(Array.isArray(species)?species:[]),...supplied().filter(v=>!genus||!v.genus||v.genus===genus).map(v=>v.species)]);
 }
 function prefill(id,values){
  const input=$(id),same=new Set(values).size===1;
  if(input.type==='checkbox'){input.checked=same&&!!values[0];input.indeterminate=!same}
  else{input.value=same?values[0]||'':'';input.placeholder=same?'Unassigned':'Mixed - keep existing values'}
  input.oninput=()=>touched.add(id);
 }
 function toggleEditor(){
  $('saveFields').hidden=$('action').value!=='save';
  $('decisionHelp').textContent='Select an existing name or enter a provisional name. New ID creates a shared provisional identifier for this selection.';
  updateImpact();
 }
 $('action').onchange=toggleEditor;
 $('makeGenus').onclick=()=>{
  $('newGenus').value='Genus_'+crypto.randomUUID().slice(0,8);
  $('newGenus').dispatchEvent(new Event('input'));
 };
 $('makeSpecies').onclick=()=>{
  $('species').value='Species_'+crypto.randomUUID().slice(0,8);
  $('species').dispatchEvent(new Event('input'));
 };
 const controls={newGenus:'genus',group:'group',species:'species',provisionalGenus:'provisional_genus',provisionalSpecies:'provisional_species',note:'note'};
 const effective=r=>drafts.get(r.accession)?.value||value(r);
 function updateImpact(){
  const summary=new Map();
  const changes=row=>Object.fromEntries([['newGenus','genus'],['group','group'],['species','species']].map(([id,k])=>
    [k,touched.has(id)?clean($(id).value):effective(row)[k]]));
  $('retainLabel').hidden=!editing.some(r=>api.retain(r,changes(r)));
  $('placementActions').hidden=$('retainLabel').hidden&&$('usePrediction').hidden&&$('useGroup').hidden;
  let removal=false;
  for(const row of editing){
   const v=changes(row),action=$('action').value;
   const impact=api.impact(context,row,{action,value:v,keep_projection:action==='save'&&$('retainPlacement').checked&&api.retain(row,v)});
   removal||=impact.removal;
   summary.set(impact.text,(summary.get(impact.text)||0)+1);
  }
  const box=$('treeImpact');box.replaceChildren();box.classList.toggle('warning',removal);
  add(box,'strong','Candidate tree impact');
  for(const [text,n] of summary)add(box,'div',text+(n>1?' × '+n:''));
  if(removal)add(box,'div','This decision removes the affected records from their current candidate tree.');
 }
 function editor(items){
  if(!items.length)return;
  if(items.length>200||items.some(r=>pending.has(r.accession)||!r.token)){
   notice('Choose up to 200 records without pending submissions.',true);return;
  }
  if(items.some(r=>r.flags?.includes('Protected accession'))){notice('Deselect protected accessions before editing.',true);return}
  if(items.some(r=>r.current.status==='excluded')&&!items.every(r=>['excluded','deferred'].includes(r.current.status))){
   notice('Restore excluded records separately before editing this selection.',true);return;
  }
  editing=items;touched=new Set();
  const edits=items.map(r=>drafts.get(r.accession)),values=items.map(effective);
  const one=items.length===1;
  write('editorTitle',one?'Review '+items[0].accession:'Edit '+sum(items.length,'record'));
  write('targets',items.map(r=>r.accession).join(', ')+(one?'':' - Only fields you change apply to the entire selection.'));
  $('action').replaceChildren();
  for(const [k,title] of Object.entries(api.actions)){
   if(k==='restore'&&!items.every(r=>['excluded','deferred'].includes(r.current.status)))continue;
   if(k==='undo'&&!items.every(r=>r.history?.length))continue;
   if(!['restore','undo'].includes(k)&&items.some(r=>r.current.status==='excluded'))continue;
   $('action').add(new Option(title,k));
  }
  if(edits[0]&&edits.every(v=>v?.action===edits[0].action))$('action').value=edits[0].action;
  $('removeDraft').hidden=!edits.some(Boolean);
  for(const [id,key] of Object.entries(controls))prefill(id,values.map(v=>v[key]));
  const prediction=api.predicted(items[0]);
  const same=prediction&&items.every(r=>api.predicted(r)===prediction);
  $('usePrediction').hidden=!same;
  $('usePrediction').textContent='Use '+prediction;
  $('usePrediction').onclick=()=>{$('newGenus').value=prediction;$('newGenus').dispatchEvent(new Event('input'))};
  const group=items[0].genus_hint?.group;
  $('useGroup').hidden=!(same&&group&&group!=='NA'&&items.every(r=>r.genus_hint?.group===group));
  $('useGroup').textContent='Use group '+(group||'');
  $('useGroup').onclick=()=>{$('group').value=group;$('group').dispatchEvent(new Event('input'))};
  $('retainPlacement').checked=items.every((r,i)=>!edits[i]||!!edits[i].keep_projection||!api.retain(r,values[i]));
  $('retainPlacement').onchange=updateImpact;
  $('group').oninput=()=>{touched.add('group');updateImpact()};
  dataList('knownGenera',[...context.genera,...supplied().map(v=>v.genus)]);
  refreshNames();
  $('newGenus').oninput=()=>{
   touched.add('newGenus');touched.add('provisionalGenus');
   const genus=clean($('newGenus').value);
   $('provisionalGenus').indeterminate=false;$('provisionalGenus').checked=!!genus&&!context.genera.includes(genus);
   $('useGroup').disabled=!!genus&&genus!==prediction;
   refreshNames();updateImpact();
  };
  $('species').oninput=()=>{
   touched.add('species');touched.add('provisionalSpecies');
   const v=clean($('species').value);
   updateImpact();
   $('provisionalSpecies').indeterminate=false;$('provisionalSpecies').checked=!!v&&!Object.values(context.species||{}).some(names=>names.includes(v));
  };
  $('metadata').open=false;$('metadataFields').replaceChildren();
  write('originals','Corrections preserve the source metadata. Clear a field to restore its original value.');
  for(const [k,title] of Object.entries(api.metadata)){
   const label=add($('metadataFields'),'label',title),input=add(label,'input');
   input.id='meta_'+k;input.maxLength=200;
   prefill(input.id,values.map((v,i)=>v.metadata[k]||original(items[i],k)));
   const source=unique(items.map(r=>original(r,k)||'—'));
   add(label,'small','Original - '+(source.length===1?source[0]:'varies by record'));
  }
  $('reason').value=edits[0]&&edits.every(v=>v?.reason===edits[0].reason)?edits[0].reason:'';
  write('editorError','');toggleEditor();$('editForm').scrollTop=0;show('editor');
 }
 function refreshAfterEdit(){
  saveDrafts();fresh();render();
  $('editor').close();
  if($('record').open)details(record,true);
  if($('review').open)preview();
 }
 $('removeDraft').onclick=()=>{for(const r of editing)drafts.delete(r.accession);refreshAfterEdit()};
 $('editForm').onsubmit=event=>{
  event.preventDefault();
  try{
   const action=$('action').value,reason=clean($('reason').value),next=new Map(drafts);
   for(const r of editing){
    const edit={accession:r.accession,token:r.token,action,reason};
    if(action==='save'){
     const v=structuredClone(effective(r));
     for(const [id,key] of Object.entries(controls))if(touched.has(id))v[key]=$(id).type==='checkbox'?$(id).checked:clean($(id).value);
     for(const k of Object.keys(api.metadata)){
      if(!touched.has('meta_'+k))continue;
      const text=clean($('meta_'+k).value);
      if(!text||text===original(r,k))delete v.metadata[k];else v.metadata[k]=text;
     }
     if($('retainPlacement').checked&&api.retain(r,v))edit.keep_projection=true;
     check((api.retain(r,v)&&!edit.keep_projection)||JSON.stringify(v)!==JSON.stringify(value(r)),r.accession+' has no changes. Edit a field or choose another decision.');
     edit.value=v;
    }
    api.validEdit(edit,r);next.set(r.accession,edit);
   }
   api.proposal(context,byAcc,next,requestId);
   drafts.clear();for(const [key,edit] of next)drafts.set(key,edit);
   stale=stale.filter(e=>!drafts.has(e.accession));
   refreshAfterEdit();
   notice(sum(editing.length,'draft')+' saved in this browser. Review before submitting.');
  }catch(e){write('editorError',e.message);$('editorError').scrollIntoView({block:'nearest'})}
 };
 function ready(){
  const connected=!!auth?.account();
  write('save',!auth?'Preview only':busy?'Saving…':connected?'Save request to GitHub':'Connect GitHub');
  $('save').hidden=!!context.preview;
  $('confirmed').parentElement.hidden=!!context.preview;
  $('save').disabled=busy||!drafts.size||!!stale.length||!auth||!$('confirmed').checked;
  $('confirmed').disabled=busy;
  for(const b of $('review').querySelectorAll('[data-close],#changes button'))b.disabled=busy;
 }
 auth?.subscribe(ready);$('confirmed').onchange=ready;
 $('review').oncancel=e=>{if(busy)e.preventDefault()};
 function preview(){
  if(!drafts.size&&!stale.length){$('review').close();return}
  const changes=$('changes');changes.replaceChildren();$('confirmed').checked=false;
  const groups=new Map();
  for(const e of drafts.values()){
   const label=e.value?describe(e.value):api.actions[e.action];groups.set(label,(groups.get(label)||0)+1);
   const r=byAcc.get(e.accession),item=add(changes,'div',undefined,'item'),top=add(item,'div',undefined,'row');
   add(top,'strong',e.accession);badge(top,e.action==='save'?'Update':api.actions[e.action],e.action==='exclude'?'excluded':'draft');
   button(top,'Edit',()=>editor([r]));
   button(top,'Remove',()=>{drafts.delete(e.accession);refreshAfterEdit()});
   showChange(item,r.current,api.decision(r,e));
   const impact=api.impact(context,r,e);
   add(item,'p',impact.text,impact.removal?'warning':'');
   add(item,'small','Reason - '+e.reason);
  }
  for(const edit of stale){
   const item=add(changes,'div',undefined,'item');
   add(item,'strong',edit.accession+' changed. Start a new draft after reviewing the current record.','error');
   add(item,'p',(edit.value?describe(edit.value):api.actions[edit.action])+' - '+edit.reason);
   button(item,'Remove outdated draft',()=>{stale=stale.filter(e=>e!==edit);refreshAfterEdit()});
  }
  write('impact',sum(drafts.size,'decision')+' on dev. '+[...groups].map(([key,n])=>key+' × '+n).join(', '));
  statusText('confirmStatus',!auth?'Preview only. Open the Candidates website to submit.':
   stale.length?'Resolve outdated drafts before saving.':'GitHub Actions validates the entire request before applying it.',!!stale.length);
  ready();show('review');
 }
 $('preview').onclick=preview;
 $('exportDrafts').onclick=()=>download('Unclassified-drafts.json',JSON.stringify({release:context.release,revision:context.revision,
   edits:[...drafts.values()],outdated:stale},null,2)+'\n','application/json');
 $('save').onclick=async()=>{
  if(busy||!$('confirmed').checked||!auth||stale.length)return;
  if(!auth.account()){$('githubSignIn').click();return}
  busy=true;ready();statusText('confirmStatus','Checking the request on dev…');
  try{
   const payload=api.proposal(context,byAcc,drafts,requestId);
   const url=await api.submit(payload,auth);
   requests.push(payload);persist(':submitted',requests);
   for(const edit of payload.edits)pending.set(edit.accession,payload.request_id);
   drafts.clear();saveDrafts();fresh();selection.clear();$('review').close();
   notice('Submitted for validation. ');
   link($('notice'),url,'View request');$('notice').append(' - ');link($('notice'),api.workflow,'Check GitHub Actions');
  }catch(e){statusText('confirmStatus',e.message,true)}
  finally{busy=false;ready();render()}
 };
 write('release',(context.preview?'Preview - ':'')+context.release);
 write('summary',sum(rows.length,'ORF1 record')+' for manual review. Predictions are provisional. Select an accession to inspect the evidence.');
 write('storage','Drafts stay in this browser until submitted. Saved decisions are shown once processing completes.');
 if(stale.length)notice('Some drafts refer to older records. Review these drafts before submitting.',true);
 else if(requests.some(s=>receipt(s.request_id)?.status==='failed'))notice('A submitted request failed. See History for details and draft recovery.',true);
 else if(pending.size){notice('A request is waiting for confirmation. ');link($('notice'),api.workflow,'Check GitHub Actions')}
 else if(requests.some(s=>receipt(s.request_id)?.status==='applied'))notice('Your saved decisions are reflected in History.');
 render();$('results').scrollTop=scope.y||0;$('results').scrollLeft=scope.x||0;
 if(scope.scroll)window.scrollTo(0,scope.scroll);
 if(byAcc.has(target))details(byAcc.get(target));
 else if(search.has('accession'))notice('This accession is no longer available here. Refresh the candidate tree.',true);
})();
