'use strict';
function createCandidateAnnotationClient(context, options={}){
 const api='https://api.github.com/repos/Laubscher/Anelloviruses';
 const request=options.fetch||globalThis.fetch.bind(globalThis), crypt=options.crypto||globalThis.crypto;
 const ascii=/^[A-Za-z0-9][A-Za-z0-9_.-]{0,63}$/;
 const hash=/^[a-f0-9]{64}$/;
 const curation=options.curation;
 const genotype=context?.schema==='scanellome-candidate-annotation-context-v1';
 if(!context||!hash.test(context.state_sha256)||!/^[A-Z][A-Za-z]+$/.test(context.genus)||
    (genotype?(!context.clusters||!context.receipts):context!==curation)){
  throw new Error('Annotation editing is unavailable for this candidate.');
 }
 const path='.github/requests/candidate-annotations/'+context.genus+'.json';
 if(genotype&&context.request_path!==path)throw new Error('Unexpected annotation request path.');
 if(curation&&(curation.schema!=='scanellome-candidate-curation-context-v1'||curation.state_sha256!==context.state_sha256||
    curation.genus!==context.genus))throw new Error('Unexpected curation context.');
 const auth=options.auth;
 let token='',login='',attempt=null,session=0,curating=null;
 function syncAuth(){
  if(!auth)return;
  const next=auth.credential(),account=auth.account();
  if(next!==token||account!==login){token=next;login=account;session++}
 }
 if(auth)auth.subscribe(syncAuth);
 const digest=async bytes=>Array.from(new Uint8Array(await crypt.subtle.digest('SHA-256',bytes)),x=>x.toString(16).padStart(2,'0')).join('');
 const bytes=text=>new TextEncoder().encode(text);
 const base64=text=>{
  const data=bytes(text);let binary='';
  for(const value of data)binary+=String.fromCharCode(value);
  return btoa(binary);
 };
 function normalized(value,field='GENOTYPE'){
  if(field==='HOST'){
   if(typeof value!=='string')throw new Error('Enter a host name.');
   const host=value.replace(/^ +| +$/g,'').replace(/ +/g,'_')||'n/a';
   if(host!=='n/a'&&!/^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/.test(host))throw new Error('Use up to 128 letters, digits, spaces, dots, underscores or hyphens, or n/a.');
   return host;
  }
  if(field!=='GENOTYPE')throw new Error('Unknown annotation field.');
  if(value==='')return 'n/a';
  if(typeof value!=='string'||(value!=='n/a'&&!ascii.test(value)))throw new Error('Use 1-64 letters, digits, dots, underscores or hyphens, or n/a.');
  return value;
 }
 async function call(url, init={}, optional=false){
  syncAuth();
  if(auth&&(!token||!login))throw new Error('Connect GitHub before saving.');
  const controller=new AbortController(),timer=setTimeout(()=>controller.abort(),30000);
  try{
   const response=await request(url,{...init,headers:{Accept:'application/vnd.github+json','X-GitHub-Api-Version':'2026-03-10',
    Authorization:'Bearer '+token,...(init.body?{'Content-Type':'application/json'}:{})},credentials:'omit',
    redirect:'error',cache:'no-store',referrerPolicy:'no-referrer',signal:controller.signal});
   if(optional&&response.status===404)return null;
   if(!response.ok){
    if(response.status===401){auth?.disconnect();token='';login='';session++;throw new Error('GitHub authentication expired. Connect again.');}
    if(response.status===403)throw new Error('GitHub refused this operation. Check repository Contents write access and branch rules.');
    if(response.status===409||response.status===422)throw new Error('GitHub changed during this save. Your unsaved changes are kept; check the current request before trying again.');
    throw new Error('GitHub request failed (HTTP '+response.status+'). Your changes are kept.');
   }
   try{return await response.json()}catch{throw new Error('GitHub returned unreadable JSON. Your changes are kept.')}

  }catch(error){
   if(error?.name==='AbortError'||error instanceof TypeError)throw new Error('GitHub could not confirm the operation. Your changes are kept; retry to check whether the request was saved.');
   throw error;
  }finally{clearTimeout(timer)}
 }
 async function readFile(name, optional=false){
  const data=await call(api+'/contents/'+name+'?ref=dev',{},optional);
  if(data===null)return null;
  if(!data||data.type!=='file'||data.encoding!=='base64'||typeof data.content!=='string'||
     !/^[a-f0-9]{40}$/.test(data.sha)||data.size>1024*1024)throw new Error('GitHub returned an unsupported annotation file.');
  let raw;
  try{raw=Uint8Array.from(atob(data.content.replace(/\s/g,'')),x=>x.charCodeAt(0))}catch{throw new Error('GitHub returned an unreadable annotation file.')}
  let value;try{value=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(raw))}catch{throw new Error('GitHub returned invalid annotation JSON.')}
  return {sha:data.sha,digest:await digest(raw),value};
 }
 async function currentState(){
  const state=await readFile('candidates/'+context.genus+'/state.json');
  if(state.digest!==context.state_sha256)throw new Error('This candidate has changed. Reload its current tree before annotating.');
 }
 function batch(edits){
  if(!Array.isArray(edits)||!edits.length||edits.length>5000)throw new Error('Save 1-5000 annotation changes at a time.');
  const seen=new Set();
  return edits.map(edit=>{
   if(edit.field==='REPRESENTATIVE'){
    const key=edit.representative,cluster=context.clusters[key],next=edit.value;
    if(edits.length!==1||!cluster||cluster.representative!==key||!hash.test(cluster.cluster_sha256)||
       !Array.isArray(cluster.members)||!cluster.members.includes(next)||key===next)throw new Error('Choose another member of this cluster.');
    if(typeof edit.reason!=='string'||!edit.reason.trim()||edit.reason.length>500||/[\x00-\x1f\x7f]/.test(edit.reason))throw new Error('Enter a short single-line reason.');
    return {field:edit.field,representative:key,value:next,reason:edit.reason.trim(),cluster_sha256:cluster.cluster_sha256};
   }
   if(edit.field==='HOST'){
    const key=edit.accession;
    if(typeof key!=='string'||seen.has('HOST:'+key)||!Object.hasOwn(context.hosts||{},key)||typeof context.hosts[key]!=='string')throw new Error('Choose an accession in this candidate.');
    seen.add('HOST:'+key);
    return {accession:key,field:'HOST',value:normalized(edit.value,'HOST')};
   }
   if(edit.field!==undefined&&edit.field!=='GENOTYPE')throw new Error('Unknown annotation field.');
   const key=edit.representative,cluster=context.clusters[key];
   if(typeof key!=='string'||seen.has(key)||!cluster||cluster.representative!==key||!hash.test(cluster.cluster_sha256))throw new Error('Choose a representative with a validated cluster.');
   seen.add(key);
   return {representative:key,field:'GENOTYPE',value:normalized(edit.value),cluster_sha256:cluster.cluster_sha256};
  }).sort((a,b)=>a.field.localeCompare(b.field,'en')||(a.accession||a.representative).localeCompare(b.accession||b.representative,'en'));
 }
 function completed(file){
  const receipt=context.receipts[file.value?.request_id];
  return receipt&&['applied','rejected'].includes(receipt.status)&&receipt.request_sha256===file.digest;
 }
 async function saveRequest(item,action,epoch){
   const {id,file,digest:expected,content}=item;
   const found=await readFile(file,true);
   if(found){
    if(found.digest!==expected)throw new Error('GitHub returned a conflicting request. Reload the candidate.');
    return {request_id:id,recovered:true,url:'https://github.com/Laubscher/Anelloviruses/blob/dev/'+file};
   }
   await currentState();
   if(epoch!==session||!token)throw new Error('GitHub was disconnected.');
   const body={message:'Request '+action+' for '+context.genus+' candidate',branch:'dev',content};
   const saved=await call(api+'/contents/'+file,{method:'PUT',body:JSON.stringify(body)});
   if(!/^[a-f0-9]{40}$/.test(saved?.commit?.sha))throw new Error('GitHub did not confirm the commit. Retry to check your request.');
   return {request_id:id,url:'https://github.com/Laubscher/Anelloviruses/commit/'+saved.commit.sha};
 }
 return {
  normalize:normalized,
  account:()=>{syncAuth();return login},
  disconnect(){auth?.disconnect();token='';login='';session++},
  async connect(value){
   if(auth)throw new Error('Use Connect GitHub in the page header.');
   token='';login='';const epoch=++session;
   if(typeof value!=='string'||!/^[!-~]{20,512}$/.test(value.trim()))throw new Error('Enter a GitHub token with Contents write access to Laubscher/Anelloviruses.');
   token=value.trim();
   try{
    const user=await call('https://api.github.com/user');
    if(epoch!==session)throw new Error('GitHub was disconnected.');
    const repo=await call(api);
    if(epoch!==session)throw new Error('GitHub was disconnected.');
    if(typeof user?.login!=='string'||repo?.full_name!=='Laubscher/Anelloviruses'||repo.permissions?.push!==true)throw new Error('This GitHub account cannot write to Laubscher/Anelloviruses.');
    login=user.login;return login;
   }catch(error){if(epoch===session)token='';throw error}
  },
  async submitTaxonomy(value){
   syncAuth();
   if(!genotype||!token||!login)throw new Error('Connect to GitHub before saving.');
   const id=value?.request_id,epoch=session;
   if(value?.schema!=='scanellome-taxonomy-proposal-v1'||value.genus!==context.genus||
      value.state_sha256!==context.state_sha256||typeof id!=='string'||
      !/^[a-f0-9]{8}-[a-f0-9]{4}-4[a-f0-9]{3}-[89ab][a-f0-9]{3}-[a-f0-9]{12}$/.test(id)||
      !Array.isArray(value.edits)||!value.edits.length||value.edits.length>5000)throw new Error('Invalid proposal for this candidate.');
   const raw=JSON.stringify(value)+'\n';
   if(bytes(raw).length>1024*1024)throw new Error('Save a smaller proposal.');
   const file='.github/requests/taxonomy/'+context.genus+'/'+id+'.json';
   return saveRequest({id,file,content:base64(raw),digest:await digest(bytes(raw))},'taxonomy review',epoch);
  },
  async submitTargetIQ(ids,reason,id){
   syncAuth();
   if(!curation||!token||!login)throw new Error('Connect to GitHub before saving.');
   const record=options.targetRecord,epoch=session;
   if(record?.curation_context!==curation)throw new Error('Reload the current candidate tree.');
   const value=targetIQRequest(record,ids,reason,id);
   const file='.github/requests/target-iq/'+context.genus+'/'+value.request_id+'.json';
   const raw=JSON.stringify(value,null,2)+'\n';
   return saveRequest({id,file,content:base64(raw),digest:await digest(bytes(raw))},'targeted IQ-TREE',epoch);
  },
  async submitCuration(selection){
   syncAuth();
   if(!curation||!token||!login)throw new Error('Connect to GitHub before saving.');
   if(attempt)throw new Error('An annotation request is pending. Reload the candidate after processing.');
   const change=curationSelection(curation,selection),signature=JSON.stringify(change),epoch=session;
   if(curating&&curating.signature!==signature)throw new Error('Check the previous request before submitting other changes.');
   if(!curating){
    const id=crypt.randomUUID(),file='.github/requests/curation/'+context.genus+'/'+id+'.json';
    const value={schema:'scanellome-candidate-curation-request-v1',genus:context.genus,request_id:id,
                 expected_state_sha256:context.state_sha256,...change};
    const raw=JSON.stringify(value,null,2)+'\n';
    curating={signature,id,file,content:base64(raw),digest:await digest(bytes(raw))};
   }
   return saveRequest(curating,change.action,epoch);
  },
  async submit(edits){
   syncAuth();
   if(!genotype||curating)throw new Error('Check the curation request and reload the candidate before annotating.');
   if(!token||!login)throw new Error('Connect to GitHub before saving.');
   const epoch=session,selected=batch(edits),signature=JSON.stringify(selected);
   if(attempt&&attempt.signature!==signature)throw new Error('A previous save is unconfirmed. Retry the same changes before editing another batch.');
   let old=await readFile(path,true);
   if(attempt&&old?.value?.request_id===attempt.value.request_id&&old.digest===attempt.digest){
    return {request_id:attempt.value.request_id,recovered:true,url:'https://github.com/Laubscher/Anelloviruses/blob/dev/'+path};
   }
   if(old&&!completed(old))throw new Error('Another annotation request is still pending for this genus. Wait for processing and reload the tree.');
   await currentState();
   if(!attempt){
    const value={schema:'scanellome-candidate-annotation-request-v1',genus:context.genus,request_id:crypt.randomUUID(),base_state_sha256:context.state_sha256,edits:selected};
    const raw=JSON.stringify(value,null,2)+'\n';
    if(bytes(raw).length>1024*1024)throw new Error('This batch is too large. Save fewer changes at a time.');
    attempt={value,signature,content:base64(raw),digest:await digest(bytes(raw))};
   }
   const fields=[...new Set(selected.map(edit=>edit.field==='HOST'?'hosts':'genotypes'))].join(' and ');
   const message=selected[0].field==='REPRESENTATIVE'?
    'Request '+context.genus+' representative change '+selected[0].representative+' to '+selected[0].value:
    'Annotate '+context.genus+' '+fields;
   const body={message,branch:'dev',content:attempt.content};
   if(old)body.sha=old.sha;
   await currentState();
   if(epoch!==session||!token)throw new Error('GitHub was disconnected. Your changes are kept.');
   const saved=await call(api+'/contents/'+path,{method:'PUT',body:JSON.stringify(body)});
   if(!/^[a-f0-9]{40}$/.test(saved?.commit?.sha))throw new Error('GitHub did not confirm a commit. Retry to check whether the request was saved.');
   return {request_id:attempt.value.request_id,url:'https://github.com/Laubscher/Anelloviruses/commit/'+saved.commit.sha};
  }
 };
}

function hostAnnotationInfo(tip,current){
 const clean=value=>{
  const text=String(value??'').trim();
  return /^(?:n\/?a|none|unknown|null|[-?])?$/i.test(text)?'':text;
 };
 const read=key=>clean(tip.node_attrs?.[key]?.value);
 const host=clean(current).replaceAll('_',' '),source=read('source_host').replaceAll('_',' ');
 const ictv=read('ictv').toLowerCase();
 const flag=['recognized','true'].includes(ictv)?'True':['not recognized','false'].includes(ictv)?'False':'';
 const fields=[
  ['Species',(read('species')||'NA')+(flag?' (ICTV='+flag+')':'')],
  ['Group',read('group')||'NA'],['Genotype',read('genotype')||'Not assigned'],
  ['Current host',host||'NA']
 ];
 if(source&&source.toLowerCase()!==host.toLowerCase())fields.push(['GenBank host',source]);
 const grid=document.createElement('span');
 grid.style.cssText='display:grid;grid-template-columns:max-content minmax(0,1fr);gap:3px 12px;overflow-wrap:anywhere;font-size:14px';
 for(const [field,value] of fields){
  const label=document.createElement('span'),detail=document.createElement('b');
  label.textContent=field;detail.textContent=value;grid.append(label,detail);
 }
 return grid;
}

function mountCandidateAnnotations(options){
 const {el,reader,getRecord,getTicket,getName}=options;
 const dialog=el('annotationDialog');
 if(!dialog)return null;
 const online=options.publicPage===true&&location.origin==='https://laubscher.github.io'&&location.pathname.startsWith('/Anelloviruses/candidates/');
 const pending=new Map();
 let client=null,context=null,selected=null,locked=false,busy=false;
 const status=message=>{el('annotationStatus').textContent=message};
 function controls(){
  el('annotationSave').disabled=busy||locked||!pending.size||!online||!client?.account();
  el('annotationAdd').disabled=busy||locked||!selected||!online;
  el('annotationValue').disabled=busy||locked||!online;
  for(const button of el('annotationPending').querySelectorAll('button'))button.disabled=busy||locked;
 }
 function sharedClient(){
  if(!context&&getRecord()?.annotation_context){
   context=getRecord().annotation_context;
   client=createCandidateAnnotationClient(context,{curation:getRecord().curation_context,auth:options.auth});
  }
  return client;
 }
 function account(){
  const login=client?.account()||options.auth?.account();
  el('annotationAccount').textContent=login?'Connected as '+login:'Close this dialog and use Connect GitHub in the page header before saving.';
 }
 function disconnect(){client?.disconnect();account();controls()}
 options.auth?.subscribe(()=>{account();controls()});
 function pendingRows(){
  const list=el('annotationPending');list.replaceChildren();
  for(const [key,edit] of pending){
   const row=document.createElement('li'),label=document.createElement('span'),button=document.createElement('button');
   label.textContent=edit.field==='HOST'?'Host - '+edit.accession+' -> '+edit.value:
    'Genotype - '+edit.representative+' -> '+edit.value+' ('+context.clusters[edit.representative].count+' sequences)';
   button.type='button';button.textContent='Remove';button.onclick=()=>{pending.delete(key);pendingRows()};
   row.append(label,button);list.append(row);
  }
  el('annotationSave').textContent='Save '+pending.size+' change'+(pending.size===1?'':'s')+' to GitHub';controls();
 }
 function select(key,host){
  const record=getRecord(),next=record?.annotation_context;
  if(!online||!next||record.candidate_publication?.status!=='current'||record.candidate_publication.state_sha256!==next.state_sha256)return;
  if(context&&context.state_sha256!==next.state_sha256){status('The candidate changed. Reload this page before editing.');return}
  sharedClient();
  account();
  const cluster=context.clusters[key];
  if(host){
   if(!Object.hasOwn(context.hosts||{},key)||typeof context.hosts[key]!=='string')return;
  }else if(!cluster||cluster.representative!==key||!Array.isArray(cluster.members)||!cluster.members.includes(key)||cluster.count!==cluster.members.length)return;
  const stack=[record.json.tree];let tip=null;
  while(stack.length){
   const node=stack.pop();
   if(node.name===key&&!node.children?.length){tip=node;break}
   stack.push(...(node.children||[]));
  }
  if(!tip||(!host&&tip.node_attrs?.representative?.value!=='Representative'))return;
  selected=host?{field:'HOST',accession:key}:{field:'GENOTYPE',representative:key};
  el('annotationTitle').textContent=host?'Edit host':'Annotate genotype';
  el('annotationSubject').textContent=host?'Accession':'Representative';
  el('annotationRepresentative').textContent=key;
  el('annotationLabel').textContent=host?'Host':'Genotype';
  el('annotationScope').textContent=host?'This change applies only to '+key+'.':'This change applies to '+cluster.count+' sequences: the representative and every sequence covered by its cluster.';
  el('annotationValue').maxLength=host?128:64;
  el('annotationHint').textContent=host?'Spaces are saved as underscores. Leave empty for n/a.':'Use letters, digits, dots, underscores or hyphens. Leave empty for n/a.';
  el('annotationValue').value=pending.get(selected.field+':'+key)?.value??(host?context.hosts[key]:cluster.values?.[key]??cluster.genotype??'n/a');
  if(host)el('annotationCurrent').replaceChildren(hostAnnotationInfo(tip,context.hosts[key]));
  else el('annotationCurrent').textContent='Current genotypes: '+cluster.genotypes.join(', ');
  const conflict=host?context.host_conflicts?.[key]:context.conflicts?.[key];el('annotationConflict').hidden=!conflict;
  el('annotationConflict').textContent=conflict?'Previous '+(host?'host':'genotype')+' annotation needs review: '+String(conflict.reason||'Metadata changed.'):'';
  el('annotationDetails').hidden=host;
  el('annotationMembers').replaceChildren();
  if(!host)for(const accession of cluster.members){const item=document.createElement('li');item.textContent=accession+' - '+(cluster.values?.[accession]??'n/a');el('annotationMembers').append(item)}
  pendingRows();dialog.showModal();
 }
 el('annotationClose').onclick=()=>dialog.close();
 el('annotationAdd').onclick=()=>{
  try{
   const value=client.normalize(el('annotationValue').value,selected.field);
   pending.set(selected.field+':'+(selected.accession||selected.representative),{...selected,value});
   el('annotationValue').value=value;
   pendingRows();status('Change added to this batch. Save to GitHub when ready.');
  }
  catch(error){status(error.message)}
 };
 el('annotationSave').onclick=async()=>{
  busy=true;controls();status('Checking the current candidate and saving to GitHub...');
  try{
   const result=await client.submit([...pending.values()]);
   pending.clear();locked=true;pendingRows();
   status('Saved to GitHub. Candidate processing is pending; this tree still shows its previous annotations. Reload after the workflow finishes.');
   const link=el('annotationCommit');link.href=result.url;link.hidden=false;
  }catch(error){status(error.message)}finally{busy=false;controls()}
 };
 addEventListener('message',event=>{
  const host=event.data?.type==='scanellome-edit-host';
  if(event.source!==reader.contentWindow||(!host&&event.data?.type!=='scanellome-annotate')||event.data.name!==getName()||event.data.ticket!==getTicket()||typeof event.data.accession!=='string')return;
  select(event.data.accession,host);
 });
 addEventListener('pagehide',()=>{if(options.auth)options.auth.suspend();else disconnect()});
 addEventListener('beforeunload',event=>{if(pending.size){event.preventDefault();event.returnValue=''}});
 if(!online)status('Open the current Candidates page on the SCANellome website to save annotations.');
 return {sharedClient,disconnect,canReplace:()=>!busy&&!locked&&!pending.size,
  available:()=>online&&getRecord()?.candidate_publication?.status==='current'&&!!getRecord()?.annotation_context&&getRecord().candidate_publication.state_sha256===getRecord().annotation_context.state_sha256};
}
