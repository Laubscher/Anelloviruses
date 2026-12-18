'use strict';
function curationSelection(context,selection){
 const {action}=selection;
 if(action==='withdraw'||action==='restore'){
  const ids=selection.accessions;
  if(!Array.isArray(ids)||!ids.length||ids.length>500)throw new Error('Select 1 to 500 accessions.');
  for(const key of ids){
   if(typeof key!=='string'||!/^[A-Za-z0-9][A-Za-z0-9_.-]*$/.test(key)||
      !(action==='withdraw'?Object.hasOwn(context.eligible,key):context.withdrawn.includes(key))){
    throw new Error('Check the accession or action for '+key+'.');
   }
  }
  if(new Set(ids).size!==ids.length)throw new Error('Each accession should appear only once.');
  return {action,accessions:[...ids].sort()};
 }
 const {review_id,species=''}=selection;
 if(!['rescreen','release','exclude'].includes(action)||typeof review_id!=='string'||
    !/^[a-f0-9]{64}$/.test(review_id)||!Object.hasOwn(context.cases,review_id))throw new Error('Select a held ORF1.');
 const item=context.cases[review_id];
 if(action==='release'){
  if(!['signal','no_signal'].includes(item.status))throw new Error('The analysis is incomplete. Run 3SEQ again before release.');
  if(typeof species!=='string'||!species.startsWith(context.genus+'-')||!item.species.includes(species))throw new Error('Choose a matching species in this genus.');
 }else if(species!=='')throw new Error('Unexpected species for this action.');
 return {action,review_id,species};
}

function mountCandidateCuration(options,annotations){
 const {el,reader,getRecord,getTicket,getName}=options;
 const dialog=el('curationDialog'),launch=el('curationOpen');
 if(!dialog||!launch||!options.publicPage||location.origin!=='https://laubscher.github.io'||!location.pathname.startsWith('/Anelloviruses/candidates/'))return null;
 const action=el('curationAction'),ids=el('curationAccessions'),cases=el('curationCase'),species=el('curationSpecies');
 const confirm=el('curationConfirm'),save=el('curationSave'),token=el('curationToken');
 let client,context,busy=false,locked=false,selection=null;
 const status=message=>{el('curationStatus').textContent=message};
 const values=()=>ids.value.split(/[\s,;]+/).filter(Boolean);
 function account(){
  el('curationAccount').textContent=client.account()?'Connected as '+client.account():'Not connected';
 }
 function controls(){
  for(const target of [action,ids,cases,species,confirm,token,el('curationConnect')])target.disabled=locked||busy;
  confirm.disabled||=!selection;
  save.disabled=busy||locked||!client.account()||!selection||!confirm.checked;
 }
 function showSelection(){
  if(locked||busy)return;
  confirm.checked=false;
  const name=action.value,bulk=['withdraw','restore'].includes(name),item=context.cases[cases.value];
  el('curationBatch').hidden=!bulk;
  el('curationHold').hidden=bulk;
  el('curationAssign').hidden=name!=='release';
  if(bulk){
   const list=el('curationList');list.replaceChildren();
   if(name==='restore'){
    for(const key of context.withdrawn){
     const button=document.createElement('button');button.type='button';
     const chosen=values().includes(key);
     button.textContent=(chosen?'Remove ':'Add ')+key;
     button.onclick=()=>{
      if(locked||busy)return;
      ids.value=(chosen?values().filter(a=>a!==key):[...values(),key]).join(', ');showSelection();
     };
     const row=document.createElement('li');row.append(button);list.append(row);
    }
   }else{
    for(const key of values().slice(0,500)){
     if(!Object.hasOwn(context.eligible,key))continue;
     const [group,label]=context.eligible[key],row=document.createElement('li');
     row.textContent=key+' - '+label+(group!=='NA'?' - Group '+group:'');list.append(row);
    }
   }
  }else if(item){
   const summary={signal:'Mosaic signal',no_signal:'No signal detected',incomplete:'Incomplete analysis'};
   el('curationNote').textContent='3SEQ - '+(summary[item.status]||'Unknown result')+
    (item.p!==''&&item.p!=null?' (adjusted p = '+item.p+')':'')+'\nMatches - '+item.species.join(', ');
  }
  selection=null;
  try{
   selection=curationSelection(context,bulk?{action:name,accessions:values()}:
     {action:name,review_id:cases.value,species:name==='release'?species.value:''});
   const verb={withdraw:'withdraw',restore:'restore',rescreen:'repeat 3SEQ for',exclude:'exclude',release:'release'};
   el('curationApproval').textContent='Confirm '+verb[name]+' '+(bulk?selection.accessions.join(', '):item.accession)+(name==='release'?' into '+selection.species:'')+'.';
   status(client.account()?'Confirm this selection before saving.':'Connect to GitHub to save this request.');
  }catch(error){el('curationApproval').textContent='Confirm selection';status(error.message)}
  controls();
 }
 function refreshCase(){
  species.replaceChildren(new Option('Choose a species',''));
  for(const label of context.cases[cases.value]?.species||[]){
   if(label.startsWith(context.genus+'-'))species.add(new Option(label,label));
  }
  showSelection();
 }
 function open(key){
  if(!available()||busy)return;
  if(locked){dialog.showModal();return}
  const record=getRecord(),next=record.curation_context;
  if(context&&context.state_sha256!==next.state_sha256)return;
  if(!context){
   context=next;
   client=annotations?.sharedClient()||createCandidateAnnotationClient(context,{curation:context});
   el('curationTarget').textContent=record.name+' '+record.version+' - Candidate generation '+record.candidate_publication.generation;
   for(const [id,row] of Object.entries(context.cases).sort((a,b)=>a[1].accession.localeCompare(b[1].accession))){
    cases.add(new Option(row.accession+' - '+row.status.replaceAll('_',' '),id));
   }
   for(const option of action.options){
    if(option.value==='restore')option.disabled=!context.withdrawn.length;
    else if(option.value!=='withdraw')option.disabled=!cases.options.length;
   }
   if(cases.options.length)action.value='rescreen';
  }
  if(key){
   if(action.value!=='withdraw')ids.value='';
   action.value='withdraw';
   ids.value=[...new Set([...values(),key])].join(', ');
  }
  account();el('curationAuth').open=!client.account();
  refreshCase();dialog.showModal();
 }
 function disconnect(){
  if(annotations)annotations.disconnect();else client?.disconnect();
  token.value='';
  if(client){account();controls()}
 }
 function available(){
  const record=getRecord();
  const current=!!record?.curation_context&&record.candidate_publication?.status==='current'&&
   record.curation_context.state_sha256===record.candidate_publication.state_sha256;
  launch.hidden=!current;return current;
 }
 launch.onclick=()=>open();
 el('curationClose').onclick=()=>dialog.close();
 dialog.addEventListener('close',()=>{token.value=''});
 action.onchange=()=>{ids.value='';refreshCase()};
 cases.onchange=refreshCase;
 ids.oninput=species.onchange=showSelection;
 confirm.onchange=controls;
 el('curationDisconnect').onclick=disconnect;
 el('curationConnect').onclick=async()=>{
  const value=token.value;token.value='';busy=true;controls();status('Connecting to GitHub...');
  try{await client.connect(value);account();status('Connected. Confirm the selection before saving.')}
  catch(error){disconnect();status(error.message)}
  finally{busy=false;controls()}
 };
 save.onclick=async()=>{
  if(locked||busy||!selection||!confirm.checked)return;
  busy=true;controls();status('Checking the candidate on GitHub...');
  try{
   const result=await client.submitCuration(selection);
   locked=true;const link=el('curationCommit');link.href=result.url;link.hidden=false;
   status('Request saved. Reload the candidate after GitHub Actions finishes.');
  }catch(error){status(error.message)}finally{busy=false;controls()}
 };
 addEventListener('message',event=>{
  if(event.source!==reader.contentWindow||event.data?.type!=='scanellome-curate'||event.data.name!==getName()||
     event.data.ticket!==getTicket()||typeof event.data.accession!=='string'||dialog.open)return;
  const key=event.data.accession,record=getRecord();
  if(!available()||!Object.hasOwn(record.curation_context.eligible,key))return;
  const stack=[record.json.tree];
  while(stack.length){
   const node=stack.pop();
   if(!node.children?.length&&node.name===key){open(key);return}
   stack.push(...(node.children||[]));
  }
 });
 addEventListener('pagehide',disconnect);
 return {available};
}
