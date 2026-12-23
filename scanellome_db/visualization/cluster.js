'use strict';
function orfRows(text,ids){
 const rows=new Map(),wanted=new Set(ids);
 let size=null;
 for(const block of text.split('>').slice(1)){
  const [header,...lines]=block.split(/\r?\n/),key=header.split(/\s/)[0];
  if(!wanted.has(key))continue;
  const row=lines.join('').toUpperCase().replaceAll('.','-');
  if(rows.has(key)||!row||!/^[A-Z*-]+$/.test(row)||(size!==null&&size!==row.length))throw new Error('Invalid ORF1 alignment.');
  size=row.length;rows.set(key,row);
 }
 if(rows.size!==wanted.size)throw new Error('This alignment does not contain every cluster member. Open the current candidate tree.');
 return rows;
}
function orfTrim(rows){
 const columns=new Uint8Array(rows[0].length);
 for(const row of rows)for(let i=0;i<row.length;i++)if(row[i]!=='-')columns[i]=1;
 return rows.map(row=>{
  let trimmed='';
  for(let i=0;i<row.length;i++)if(columns[i])trimmed+=row[i];
  return trimmed;
 });
}
function orfDifferences(a,b){
 const gaps=[];
 let substitutions=0,gapSites=0;
 for(let i=0;i<a.length;i++){
  if(a[i]===b[i])continue;
  const side=a[i]==='-'?0:b[i]==='-'?1:-1;
  if(side===-1){substitutions++;continue}
  gapSites++;
  const prior=gaps[gaps.length-1];
  if(prior&&prior.end===i&&prior.side===side)prior.end++;
  else gaps.push({start:i,end:i+1,side});
 }
 return {gaps,substitutions,gapSites};
}
async function orfData(record,ids){
 const tips=record.cluster_orf1;
 let source=record,group='';
 if(record.preview?.whole_tree){
  group=tips[ids[0]].group;
  const slug=record.name.toLowerCase();
  if(!/^[A-Z]+$/.test(group)||!/^[a-z]+$/.test(slug)||!ids.every(id=>tips[id]?.group===group))throw new Error('No shared alignment available.');
  const url=slug+'-'+group.toLowerCase()+'.html';
  const response=await fetch(url,{mode:'same-origin',redirect:'error',credentials:'omit',signal:AbortSignal.timeout(45000)});
  if(!response.ok)throw new Error('Open the group tree once its alignment is available.');
  const payload=(await response.text()).match(/<script type="application\/json" id="payload">([^<]+)</);
  source=payload&&JSON.parse(payload[1]).sets?.[slug];
  if(source?.name!==record.name||source.preview?.group!==group||source.candidate_publication?.status!=='current'||
     source.candidate_publication.state_sha256!==record.candidate_publication.state_sha256)throw new Error('This group has a different candidate version. Reload the current tree.');
 }
 const [nt,aa]=await Promise.all(['codons','aa'].map(async label=>{
  const response=await readAlignment(source,label,group);
  return orfRows(await response.text(),ids);
 }));
 const rows=new Map();
 await Promise.all(ids.map(async id=>{
  const aligned=nt.get(id),pep=aa.get(id),tip=tips[id],raw=aligned.replaceAll('-','')+tip.stop;
  if(aligned.length!==pep.length*3||!globalThis.crypto?.subtle)throw new Error('Open this tree in a current browser to verify the alignment.');
  const sum=await crypto.subtle.digest('SHA-256',new TextEncoder().encode(raw));
  if(Array.from(new Uint8Array(sum),n=>n.toString(16).padStart(2,'0')).join('')!==tip.sha)throw new Error('ORF1 differs from the candidate for '+id+'. Refresh the tree.');
  rows.set(id,{nt:raw,aa:pep.replaceAll('-',''),alignedNT:aligned,alignedAA:pep});
 }));
 return rows;
}
function mountClusterView(options,editor){
 const {el,getTicket,getRecord}=options,dialog=el('orfDialog');
 if(!dialog)return;
 let serial=0,working=false,saved=false,state=null;
 const put=(id,text)=>{el(id).textContent=text};
 const valid=()=>state&&state.ticket===getTicket()&&getRecord()===state.record;
 const status=(text,error=false)=>{
  el('orfStatus').setAttribute('role',error?'alert':'status');put('orfStatus',text);
 };
 const close=()=>{if(!working)dialog.close()};
 el('orfClose').onclick=close;
 dialog.oncancel=e=>{if(working)e.preventDefault()};
 dialog.onclose=()=>{serial++;state=null;el('orfMembers').replaceChildren();el('orfAlign').replaceChildren()};
 function output(keys,molecule,aligned=false,cluster=false){
  if(!valid())return;
  const {record,rows,rep}=state;
  const data=aligned?orfTrim(keys.map(id=>rows.get(id)['aligned'+molecule])):keys.map(id=>rows.get(id)[molecule.toLowerCase()]);
  const fasta=keys.map((id,i)=>{
   const tags=record.proposed_metadata[id];
   const label=[id,'GENUS='+record.name,'GROUP='+tags.GROUP,'SPECIES='+tags.SPECIES,'GENOTYPE='+tags.GENOTYPE,'HOST='+tags.HOST,'ICTV='+tags.ICTV].join(',');
   return '>'+label+'\n'+data[i]+'\n';
  }).join('');
  save((cluster?rep+'_cluster':keys[0])+'_ORF1_'+molecule+(aligned?'.aligned':'')+'.fasta',fasta);
 }
 function writeRows(){
  const {record,ids,rep,rows,other,selected}=state;
  el('orfMembers').replaceChildren();
  for(const id of ids){
   const tr=el('orfMembers').insertRow(),row=rows.get(id),pair=record.cluster_orf1[id].nt;
   const cell=text=>{const x=tr.insertCell();x.textContent=text;return x};
   const button=(x,label,action)=>{
    const b=document.createElement('button');b.type='button';b.textContent=label;b.onclick=action;b.setAttribute('aria-label',label+' '+id);x.append(b);return b;
   };
   const name=cell((id===rep&&state.cluster?'★ ':'')+id);
   if(selected===id){const label=document.createElement('span');label.className='orfBadge';label.textContent='Selected tip';name.append(label)}
   cell(row.nt.length);cell(row.aa.length);
   const pct=cell(id===rep&&state.cluster?'Reference':pair?(100*pair[0]/pair[1]).toFixed(2)+'%':'—');
   if(pair)pct.title=pair[0]+' / '+pair[1]+' direct NT alignment columns';
   const downloads=cell('');
   for(const unit of ['NT','AA']){
    const b=button(downloads,unit,()=>output([id],unit));
    b.className='orfDownload';
    b.title='Download '+id+' ORF1 '+unit+' FASTA';
    b.setAttribute('aria-label',b.title);
   }
   if(other){
    const pick=cell('');
    if(id===rep)pick.textContent='Current';
    else{
     const b=button(pick,'Compare',()=>{if(!working&&id!==state.other)choose(id)});
     b.dataset.member=id;
    }
   }
  }
 }
 function moveGap(step){
  const {gaps,blocks,width,rep,other}=state;
  if(!gaps.length)return;
  state.gap=(state.gap+step+gaps.length)%gaps.length;
  const gap=gaps[state.gap],box=el('orfAlign'),block=blocks[Math.floor(gap.start/width)];
  put('orfGap','Gap '+(state.gap+1)+' of '+gaps.length+' - '+(gap.end-gap.start)+' '+state.unit.toLowerCase()+' in '+(gap.side?other:rep));
  box.scrollTop+=block.getBoundingClientRect().top-box.getBoundingClientRect().top-18;
 }
 function compare(unit){
  const {rep,other,rows}=state;
  if(!other)return;
  state.unit=unit;
  for(const key of ['NT','AA'])el('orf'+key).setAttribute('aria-pressed',String(key===unit));
  const pair=orfTrim([rep,other].map(key=>rows.get(key)['aligned'+unit]));
  const {gaps,gapSites,substitutions}=orfDifferences(...pair);
  put('orfComparison',rep+' vs '+other);
  put('orfStats',substitutions+(substitutions===1?' substitution':' substitutions')+' - '+
    gapSites+(gapSites===1?' gap column':' gap columns'));
  el('orfNext').disabled=el('orfBack').disabled=gaps.length<2;
  el('orfNext').hidden=el('orfBack').hidden=gaps.length<2;
  put('orfGap','No gaps');
  const box=el('orfAlign');box.replaceChildren();
  const width=Math.min(90,Math.max(9,Math.floor((box.clientWidth-155)/25)*3)),pos=[0,0];
  Object.assign(state,{gap:0,blocks:[],width,gaps});
  for(let from=0;from<pair[0].length;from+=width){
   const block=document.createElement('div');block.className='orfBlock';state.blocks.push(block);
   for(const [n,id] of [rep,other].entries()){
    const seq=document.createElement('span'),name=document.createElement('b'),first=pos[n]+1;
    const end=Math.min(from+width,pair[0].length);
    for(let i=from;i<end;i++){
     const letter=pair[n][i],opposite=pair[1-n][i];
     if(letter!=='-')pos[n]++;
     if(letter===opposite){seq.append(letter);continue}
     const mark=document.createElement('mark');mark.textContent=letter;
     if(letter==='-'||opposite==='-')mark.className='indel';
     mark.title=id+' - '+(letter==='-'?'gap':'position '+pos[n]);seq.append(mark);
    }
    name.textContent=id.padEnd(Math.max(rep.length,other.length))+' '+(first<=pos[n]?String(first):'–').padStart(4);
    block.append(name,seq);
   }
   box.append(block);
  }
  box.scrollTop=0;box.scrollLeft=0;moveGap(0);
 }
 function permission(){
  if(!valid())return 'Reload the current candidate.';
  if(state.cluster?.projected)return 'Representative changes are unavailable for provisional clusters.';
  if(state.record.cluster_orf1[state.rep].exemplar)return 'This representative is an ICTV exemplar. The cluster is read-only here.';
  if(!editor?.available())return 'Preview only. Open the current candidate tree on the SCANellome website to save a change.';
  if(saved)return 'Request saved. Reload after candidate processing finishes.';
  if(!editor.canReplace())return 'Finish pending annotations and reload this tree first.';
  if(!options.auth?.account())return 'Connect GitHub in the page header to save a request.';
  return '';
 }
 function controls(){
  if(!valid()||!state.other)return;
  const deny=permission();
  const okay=el('orfConfirm').checked&&el('orfReason').value.trim().length>0;
  el('orfSubmit').disabled=working||!!deny||!okay;
  el('orfClose').disabled=working;
  el('orfReason').disabled=el('orfConfirm').disabled=working||saved;
  for(const b of el('orfMembers').querySelectorAll('[data-member]'))b.disabled=working;
  if(!working&&!saved)status(deny);
 }
 function choose(id){
  const {rep,unit,record}=state;
  state.other=id;
  for(const b of el('orfMembers').querySelectorAll('[data-member]')){
   const on=b.dataset.member===id;
   b.setAttribute('aria-pressed',String(on));b.closest('tr').setAttribute('aria-selected',String(on));
  }
  el('orfChange').open=false;
  el('orfActions').hidden=!!state.cluster?.projected;
  el('orfReceipt').hidden=true;
  el('orfConfirm').checked=false;el('orfReason').value='';
  const lock=record.cluster_orf1[rep].exemplar;
  el('orfForm').hidden=!!lock;
  el('orfChange').toggleAttribute('data-locked',!!lock);
  el('orfSelectionHint').hidden=!!lock||state.ids.length<3;
  put('orfActionLabel',lock?'Protected ICTV exemplar':'Change representative');
  put('orfTarget',lock?rep:rep+' → '+id);
  put('orfEffect',lock?'The current representative is fixed by the ICTV reference policy.':
    'The workflow keeps '+id+' as a representative and checks each cluster member against it. '+
    'For members below 91% nucleotide identity, it tries other eligible representatives in the same group and species, then adds representatives if needed. '+
    rep+' stays in the '+record.name+' '+record.version+' candidate on dev. Published releases stay unchanged.');
  put('orfDecision','Replace '+rep+' with '+id+' and recheck the cluster.');
  status(saved?'Request saved. Reload after the workflow finishes.':'');controls();compare(unit);
 }
 el('orfBack').onclick=()=>moveGap(-1);
 el('orfNext').onclick=()=>moveGap(1);
 for(const unit of ['NT','AA']){
  el('orf'+unit).onclick=()=>compare(unit);
  el('orfGroup'+unit).onclick=()=>output(state.ids,unit,false,true);
  el('orfAlign'+unit).onclick=()=>output(state.ids,unit,true,true);
 }
 el('orfReason').oninput=el('orfConfirm').onchange=controls;
 options.auth?.subscribe(controls);
 el('orfSubmit').onclick=async()=>{
  if(!valid()||working||permission()||!el('orfConfirm').checked||!el('orfReason').value.trim())return;
  const {rep,other}=state;
  working=true;controls();status('Checking the current candidate on dev…');
  let failure;
  try{
   const result=await editor.sharedClient().submit([{field:'REPRESENTATIVE',representative:rep,value:other,reason:el('orfReason').value.trim()}]);
   saved=true;el('orfReceipt').href=result.url;el('orfReceipt').hidden=false;
   status('Request saved for '+rep+' → '+other+'. Reload after the workflow finishes to check the result.');
  }catch(e){failure=e.message}
  finally{working=false;controls();if(failure)status(failure,true)}
 };
 window.scanHasORF1=(ticket,id)=>ticket===getTicket()&&typeof id==='string'&&Object.hasOwn(getRecord()?.cluster_orf1||{},id);
 window.scanOpenORF1=async(ticket,selected)=>{
  if(!window.scanHasORF1(ticket,selected)||dialog.open||working)return;
  const name=++serial,record=getRecord(),cluster=window.scanGetCluster(ticket,selected);
  const rep=cluster?.representative||selected,ids=[rep,...(cluster?.members||[]).filter(id=>id!==rep)];
  put('orfTitle','ORF1 - '+(cluster?'Cluster '+rep:selected));
  const species=record.proposed_metadata[selected].SPECIES.replaceAll('_',' ');
  put('orfInfo',species+' - '+record.version+' - '+ids.length+(ids.length===1?' sequence':' sequences')+
      (cluster?' - ★ '+rep+' is the current representative.':''));
  el('orfBody').hidden=true;el('orfLoad').hidden=false;put('orfLoad','Loading and verifying the ORF1 alignment…');
  dialog.showModal();
  try{
   const rows=await orfData(record,ids);
   if(name!==serial||ticket!==getTicket()||!dialog.open)return;
   const other=selected===rep?ids[1]:selected;
   state={ticket,selected,record,cluster,ids,rep,other,rows,unit:record.molecule==='nt'?'NT':'AA'};
   el('orfLoad').hidden=true;el('orfBody').hidden=false;
   for(const key of ['orfFiles','orfCompare','orfActions','orfPairLabel'])el(key).hidden=!other;
   put('orfNote','NT FASTA preserves the original ORF1, including any terminal stop. AA and aligned files follow the tree alignment.'+
     (other?' Identity uses the direct NT comparison with '+rep+'.':'')+
     (cluster?.projected?' This cluster includes provisional assignments. Its representative is read-only.':''));
   writeRows();if(other)choose(other);
   dialog.scrollTop=0;
  }catch(e){el('orfBody').hidden=true;el('orfLoad').hidden=false;put('orfLoad',e.message+' Reopen the current tree to retry.')}
 };
}
