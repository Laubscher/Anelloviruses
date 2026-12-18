'use strict';
function curationSelection(context,selection){
 const {action}=selection;
 if(action==='revise_start'){
  const {accessions,start_nt,sequence_sha256}=selection;
  if(!Array.isArray(accessions)||accessions.length!==1||typeof accessions[0]!=='string'||
     !Object.hasOwn(context.eligible,accessions[0])||!Object.hasOwn(context.starts||{},accessions[0])){
   throw new Error('Choose one eligible ORF1.');
  }
  const [hash,size]=context.starts[accessions[0]];
  if(typeof sequence_sha256!=='string'||!/^[a-f0-9]{64}$/.test(sequence_sha256)||hash!==sequence_sha256||
     !Number.isSafeInteger(start_nt)||start_nt<=1||(start_nt-1)%3||start_nt>size-5){
   throw new Error('Check the original ORF1 and the selected start.');
  }
  return {action,accessions:[accessions[0]],start_nt,sequence_sha256};
 }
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

function startAlignmentRow(fasta,key){
 let offset=0,match=null;
 while(offset<fasta.length){
  const end=fasta.indexOf('\n',offset),next=fasta.indexOf('\n>',offset);
  if(end<0)break;
  if(fasta.slice(offset,end).split(/\s+/,1)[0]==='>'+key){
   if(match!==null)throw new Error('Duplicate accession in the alignment.');
   match=fasta.slice(end+1,next===-1?undefined:next).replace(/[\s.-]/g,'');
  }
  if(next===-1)break;
  offset=next+1;
 }
 if(!match)throw new Error('Accession missing from the alignment.');
 return match;
}

async function startSource(record,key){
 const [hash,size,last]=record.curation_context.starts[key];
 const read=async label=>startAlignmentRow(await decompress(record.fasta[label]),key);
 let [nt,aa]=await Promise.all([read('codons'),read('aa')]);
 if(nt.length!==aa.length*3||!/^[ACGTRYSWKMBDHVN]+$/.test(nt)||!/^[A-Z]+$/.test(aa)){
  throw new Error('The nucleotide and amino acid alignments do not match.');
 }
 // Candidate alignments omit a certain terminal stop. Restore it only if the
 // exact source length and the SHA-256 of the unaligned record both agree.
 if(nt.length+3===size){nt+=last;aa+='*'}
 const bytes=new TextEncoder().encode(nt);
 const digest=await crypto.subtle.digest('SHA-256',bytes);
 const actual=Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,'0')).join('');
 if(size!==nt.length||nt.length!==aa.length*3||actual!==hash){
  throw new Error('This alignment differs from the stored ORF1. Reload the current tree.');
 }
 return {key,hash,nt,aa};
}

function mountStartEditor({el,getRecord},changed){
 const accession=el('startAccession'),position=el('startPosition'),grid=el('startGrid');
 const reset=el('startUndo'),body=el('startBody'),loading=el('startLoading');
 const switches=el('startEditor').querySelectorAll('button[data-mode]');
 let source=null,serial=0,blocked=false,requested=null;
 function init(keys){
  const fragment=document.createDocumentFragment();
  fragment.append(new Option('Choose a tip',''));
  for(const key of keys)fragment.append(new Option(key,key));
  accession.replaceChildren(fragment);
 }
 function disabled(value){
  blocked=value;
  accession.disabled=position.disabled=value;
  reset.disabled=value||position.value==='1';
  for(const button of grid.querySelectorAll('button'))button.disabled=value;
 }
 function render(){
  const {nt,aa}=source;
  const cells=document.createDocumentFragment();
  position.replaceChildren();
  for(let i=0;i<aa.length;i++){
   const start=i*3+1,codon=nt.slice(i*3,i*3+3);
   const choice=i===0||codon==='ATG'||codon==='ACG';
   const tile=document.createElement(choice?'button':'div');
   const label='NT '+start+' · '+codon+' · '+(aa[i]==='*'?'Stop':'AA '+(i+1)+' ('+aa[i]+')');
   tile.title=label;
   if(choice){
    position.add(new Option(label+(i===0?' · Original':''),String(start)));
    tile.type='button';tile.setAttribute('aria-label',label);
    tile.dataset.startNt=start;
    tile.onclick=()=>choose(start,false);
   }
   const number=document.createElement('small'),dna=document.createElement('span'),protein=document.createElement('strong');
   dna.textContent=codon;protein.textContent=aa[i];
   tile.append(number,dna,protein);cells.append(tile);
  }
  grid.replaceChildren(cells);
  setMode(grid.dataset.mode);
  body.hidden=false;grid.scrollTop=0;
  choose(1,false);
 }
 function setMode(mode){
  grid.dataset.mode=mode;
  switches.forEach(b=>b.setAttribute('aria-pressed',b.dataset.mode===mode));
  Array.from(grid.children).forEach((tile,i)=>tile.firstChild.textContent=(mode==='aa'?i:3*i)+1);
  if(source&&position.value)sample(Number(position.value));
  const units=mode==='aa'?'AA':'NT';
  el('startHelp').textContent='Choose a highlighted ATG or ACG in the original frame. '+units+' positions start at 1 in the stored ORF1, skipping alignment gaps.';
 }
 function sample(start){
  const {nt,aa}=source,idx=(start-1)/3;
  const first=grid.dataset.mode==='nt'?
   nt.slice(start-1,start+20).match(/.../g).join(' ')+(nt.length>start+20?'…':''):
   aa.slice(idx,idx+28)+(aa.length>idx+28?'…':'');
  const code=el('startPreview').querySelector('code');
  if(code)code.textContent=first;
 }
 function choose(start,scroll){
  if(!source||blocked)return;
  const {nt,key,hash}=source;
  const idx=(start-1)/3,codon=nt.slice(start-1,start+2);
  position.value=String(start);
  const selected=grid.children[idx];
  Array.from(grid.children).forEach((tile,i)=>{
   tile.classList.toggle('trimmed',i<idx);
   if(tile.tagName==='BUTTON')tile.setAttribute('aria-pressed',i===idx);
  });
  if(scroll)grid.scrollTop+=selected.getBoundingClientRect().top-grid.getBoundingClientRect().top-grid.clientHeight/2;
  const preview=el('startPreview'),heading=document.createElement('b');
  heading.textContent=(idx?'Proposed':'Original')+' start at NT '+start+' ('+codon+'), AA '+(idx+1)+' · '+(nt.length-start+1)+' nt'+(idx?' · '+(start-1)+' nt removed':'');
  preview.replaceChildren(heading,document.createElement('code'));
  sample(start);
  const warning=el('startWarning');
  let issue='';
  if(position.length===1)issue='No other ATG or ACG in this reading frame.';
  else if(idx&&nt.length-start+1<1800)issue='The revised ORF1 is shorter than the 1,800 nt minimum.';
  else if(idx&&!['TAG','TAA','TGA'].includes(nt.slice(-3)))issue='Check the terminal stop before submitting a revision.';
  else if(idx){
   for(let offset=start+2;offset<nt.length-3;offset+=3){
    if(['TAG','TAA','TGA'].includes(nt.slice(offset,offset+3))){
     issue='The selected interval contains an internal stop.';
     break;
    }
   }
  }
  warning.hidden=!issue;warning.textContent=issue;
  requested=idx&&!issue?{action:'revise_start',accessions:[key],start_nt:start,sequence_sha256:hash}:null;
  changed();
 }
 async function load(key){
  const ticket=++serial,record=getRecord();
  accession.value=key;
  source=requested=null;
  body.hidden=true;loading.hidden=false;
  grid.replaceChildren();position.replaceChildren();
  loading.textContent=key?'Verifying the stored ORF1…':'Select an accession in this tree.';
  const [group,label]=record.curation_context.eligible[key]||[];
  el('startSpecies').textContent=key?label+(group&&group!=='NA'?' · Group '+group:''):'';
  changed();
  if(!key)return;
  try{
   const result=await startSource(record,key);
   if(serial!==ticket||getRecord()!==record)return;
   source=result;
   loading.hidden=true;
   render();
  }catch(error){
   if(serial!==ticket)return;
   loading.hidden=false;loading.textContent=error.message;
  }
 }
 switches.forEach(b=>b.onclick=()=>setMode(b.dataset.mode));
 accession.onchange=()=>load(accession.value);
 position.onchange=()=>choose(Number(position.value),true);
 reset.onclick=()=>choose(1,true);
 return {init,disabled,load,key:()=>accession.value,selection:()=>requested};
}

function mountCandidateCuration(options,annotations){
 const {el,reader,getRecord,getTicket,getName}=options;
 const dialog=el('curationDialog'),launch=el('curationOpen');
 if(!dialog||!launch)return null;
 const online=options.publicPage===true&&location.origin==='https://laubscher.github.io'&&location.pathname.startsWith('/Anelloviruses/candidates/');
 if(!online){
  el('curationRemote')?.remove();
  if(location.protocol!=='file:')return null;
  el('startOffline').hidden=false;
  dialog.querySelector('.curationChoice').hidden=true;
  launch.textContent='Preview ORF1 start';
 }
 const action=el('curationAction'),ids=el('curationAccessions'),cases=el('curationCase'),species=el('curationSpecies');
 const confirm=el('curationConfirm'),save=el('curationSave'),token=el('curationToken');
 let client,context,busy=false,locked=false,selection=null;
 const starts=mountStartEditor(options,()=>{if(action.value==='revise_start')showSelection()});
 const status=message=>{el('curationStatus').textContent=message};
 const values=()=>ids.value.split(/[\s,;]+/).filter(Boolean);
 function account(){
  el('curationAccount').textContent=client.account()?'Connected as '+client.account():'Not connected';
 }
 function controls(){
  starts.disabled(locked||busy);
  if(!online)return;
  for(const target of [action,ids,cases,species,confirm,token,el('curationConnect')])target.disabled=locked||busy;
  confirm.disabled||=!selection;
  save.disabled=busy||locked||!client.account()||!selection||!confirm.checked;
 }
 function showSelection(){
  if(locked||busy)return;
  if(online)confirm.checked=false;
  const name=action.value,bulk=['withdraw','restore'].includes(name),item=context.cases[cases.value];
  const editing=name==='revise_start';
  dialog.classList.toggle('start-mode',editing);
  el('curationTitle').textContent=editing?'Edit ORF1 start':'Curate accessions';
  el('startEditor').hidden=!editing;
  el('curationBatch').hidden=!bulk;
  el('curationHold').hidden=bulk||editing;
  el('curationAssign').hidden=name!=='release';
  if(editing){
   if(!online){
    controls();return;
   }
   selection=null;
   const proposal=starts.selection();
   el('curationApproval').textContent='Confirm the proposed start';
   try{
    if(proposal){
     selection=curationSelection(context,proposal);
     el('curationApproval').textContent='Withdraw '+selection.accessions[0]+' now and reassess the ORF1 starting at NT '+selection.start_nt+' on the next update.';
    }
    status(!selection?'Choose a different start to prepare a request.':client.account()?'Confirm the selected start before saving.':'Connect to GitHub to save this request.');
   }catch(error){status(error.message)}
   controls();return;
  }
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
   if(online)client=annotations?.sharedClient()||createCandidateAnnotationClient(context,{curation:context});
   const keys=[],pending=[record.json.tree];
   while(pending.length){
    const node=pending.pop();
    if(node.children?.length)pending.push(...node.children);
    else if(Object.hasOwn(context.starts||{},node.name)&&Object.hasOwn(context.eligible,node.name))keys.push(node.name);
   }
   starts.init(keys.sort());
   el('curationTarget').textContent=record.name+' '+record.version+' - Candidate generation '+record.candidate_publication.generation;
   for(const [id,row] of Object.entries(context.cases).sort((a,b)=>a[1].accession.localeCompare(b[1].accession))){
    cases.add(new Option(row.accession+' - '+row.status.replaceAll('_',' '),id));
   }
   for(const option of action.options){
    if(option.value==='revise_start')option.disabled=!keys.length;
    else if(option.value==='restore')option.disabled=!context.withdrawn.length;
    else if(option.value!=='withdraw')option.disabled=!cases.options.length;
   }
   if(!online)action.value='revise_start';
   else if(cases.options.length)action.value='rescreen';
  }
  if(key&&Object.hasOwn(context.starts||{},key)&&!(action.value==='withdraw'&&values().length)){
   action.value='revise_start';
   starts.load(key);
  }else if(key&&online){
   if(action.value!=='withdraw')ids.value='';
   action.value='withdraw';
   ids.value=[...new Set([...values(),key])].join(', ');
  }
  if(online){
   account();
   el('curationAuth').open=!client.account()&&action.value!=='revise_start';
  }
  refreshCase();dialog.showModal();dialog.scrollTop=0;
 }
 function disconnect(){
  if(annotations)annotations.disconnect();else client?.disconnect();
  token.value='';
  if(client){account();controls()}
 }
 function available(){
  const record=getRecord();
  const current=!!record?.curation_context&&record.candidate_publication?.status==='current'&&
   record.curation_context.state_sha256===record.candidate_publication.state_sha256&&
   (online||Object.keys(record.curation_context.starts||{}).length>0);
  launch.hidden=!current;return current;
 }
 launch.onclick=()=>open();
 el('curationClose').onclick=()=>dialog.close();
 action.onchange=()=>{
  const current=values();
  ids.value=action.value==='withdraw'?starts.key():'';
  if(action.value==='revise_start'&&!starts.key())starts.load(current.length===1&&Object.hasOwn(context.starts||{},current[0])?current[0]:'');
  refreshCase();
 };
 cases.onchange=refreshCase;
 ids.oninput=species.onchange=showSelection;
 if(online){
  confirm.onchange=controls;
  dialog.addEventListener('close',()=>{token.value=''});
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
  addEventListener('pagehide',disconnect);
 }
 addEventListener('message',event=>{
  if(!reader||event.source!==reader.contentWindow||event.data?.type!=='scanellome-curate'||event.data.name!==getName()||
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
 return {available,open};
}
