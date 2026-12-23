'use strict';
// Use the original topology for each molecule. Auspice can hide tips when
// filtering, and internal node names are not shared between NT and AA.
function targetIQTips(tree,branch){
 const tips=new Set(),stack=[tree];
 let found=branch===undefined;
 while(stack.length){
  const node=stack.pop();
  if(!found&&node.name===branch){found=true;stack.length=0}
  if(node.children?.length)stack.push(...node.children);
  else if(found)tips.add(node.name);
 }
 return tips;
}
function targetIQIds(text){
 return text.split(/[\s,;]+/).filter(Boolean);
}
function targetIQProblem(tips,ids,reason){
 if(ids.length!==new Set(ids).size)return 'Remove duplicate accessions.';
 const invalid=ids.findIndex(id=>typeof id!=='string'||!/^[A-Za-z0-9][A-Za-z0-9_.-]*$/.test(id)||!tips.has(id));
 if(invalid!==-1)return 'Choose tips from this tree. Unknown accession “'+String(ids[invalid]).slice(0,60)+'”.';
 if(ids.length<4||ids.length>200)return 'Choose 4 to 200 distinct tips.';
 if(!reason||[...reason].length>500||/[\p{Cc}\p{Cs}]/u.test(reason.replace(/[\n\t]/g,''))){
  return 'Enter a reason in 1 to 500 characters. Use only tabs and line breaks for formatting.';
 }
 return '';
}
function targetIQRequest(record,ids,note,id){
 const state=record.candidate_publication,context=record.curation_context;
 if(state?.status!=='current'||!Number.isSafeInteger(state.generation)||state.generation<0||
    state.target_version!==record.version||
    record.iqtree?.engine!=='FastTree'||record.preview?.input_kind!=='candidate_sequences'||record.preview.targeted||
    context?.schema!=='scanellome-candidate-curation-context-v1'||context.genus!==record.name||
    !/^[A-Z][A-Za-z]+$/.test(record.name)||!/^[a-f0-9]{64}$/.test(state.state_sha256)||state.state_sha256!==context.state_sha256){
  throw new Error('Reload the current FastTree candidate before requesting a review.');
 }
 if(typeof id!=='string'||!/^[a-f0-9]{8}-[a-f0-9]{4}-4[a-f0-9]{3}-[89ab][a-f0-9]{3}-[a-f0-9]{12}$/.test(id)){
  throw new Error('Invalid review identifier.');
 }
 if(!Array.isArray(ids)||typeof note!=='string')throw new Error('Enter tip IDs and a reason for review.');
 const reason=note.trim(),problem=targetIQProblem(targetIQTips(record.json.tree),ids,reason);
 if(problem)throw new Error(problem);
 return {schema:'scanellome-target-iq-v1',request_id:id,genus:record.name,target_version:state.target_version,
  generation:state.generation,expected_state_sha256:state.state_sha256,accessions:ids,reason};
}
function mountTargetIQ({auth,el,record,getRecord,getTicket,publicPage}){
 const button=el('targetIQOpen');
 if(!publicPage||!button)return null;
 const context=record.curation_context,tips=targetIQTips(record.json.tree);
 const pending=new Set([...(record.preview.no_hit_accessions||[]),...(record.preview.multiple_species_accessions||[])]);
 const client=createCandidateAnnotationClient(context,{curation:context,auth,targetRecord:record});
 const dialog=document.createElement('dialog');
 dialog.id='targetIQDialog';
 dialog.setAttribute('aria-labelledby','targetIQTitle');
 dialog.innerHTML=`<div class="top"><h2 id="targetIQTitle">Request IQ-TREE</h2>
  <button id="targetIQClose" type="button" aria-label="Close">×</button></div>
 <div class="content">
  <h3 id="targetIQMeta"></h3>
  <p>Build NT and AA trees for a focused review. The candidate and its assignments stay unchanged.</p>
  <label for="targetIQIds">Accessions <span class="iqCounts" id="targetIQCount"></span></label>
  <textarea id="targetIQIds" rows="4" spellcheck="false" autocomplete="off" aria-describedby="targetIQHelp"></textarea>
  <div id="targetIQHelp" class="hint">Paste 4–200 tip IDs separated by spaces, commas or line breaks. To add from the tree, close this panel. Click a tip or Shift-click a branch, then choose Add. A clade includes all its tips, even those hidden by filters.</div>
  <label for="targetIQReason">Reason for review <span class="iqCounts" id="targetIQLength"></span></label>
  <textarea id="targetIQReason" rows="2" placeholder="What should the reviewer check?"></textarea>
  <p id="targetIQStatus" role="status" aria-live="polite"></p>
  <p id="targetIQAccount" class="hint"></p>
  <label id="targetIQReview"><input type="checkbox" id="targetIQConfirm">I reviewed these tips and agree to publish the request and reason on the dev branch.</label>
  <div class="actions">
   <button type="button" id="targetIQSend">Submit to GitHub</button>
   <button type="button" id="targetIQExport">Download JSON</button>
   <button type="button" id="targetIQReset" hidden>New request</button>
  </div>
  <p hidden id="targetIQResult"><a id="targetIQCommit" target="_blank" rel="noopener noreferrer">View request</a> |
   <a href="https://github.com/Laubscher/Anelloviruses/actions/workflows/target-iq.yml" target="_blank" rel="noopener noreferrer">Track in Actions</a>.
   When the run succeeds, download <code id="targetIQArtifact"></code>.</p>
 </div>`;
 document.body.append(dialog);
 const ids=el('targetIQIds'),reason=el('targetIQReason'),confirm=el('targetIQConfirm');
 const send=el('targetIQSend'),download=el('targetIQExport'),status=el('targetIQStatus');
 el('targetIQMeta').textContent=record.name+' '+record.version+' | generation '+record.candidate_publication.generation;
 let busy=false,done=false,requestId=null;
 function report(message,error=false){
  status.textContent=message;status.dataset.error=String(error);
 }
 function refresh(){
  const selected=targetIQIds(ids.value),unique=new Set(selected),note=reason.value.trim();
  const problem=targetIQProblem(tips,selected,note),login=client.account();
  const held=[...unique].filter(acc=>pending.has(acc)).length;
  el('targetIQCount').textContent=unique.size+' tips'+(held?' | '+held+' pending':'');
  el('targetIQLength').textContent=[...note].length+' / 500';
  el('targetIQAccount').textContent=login?'Connected as '+login+'.':'Use Connect GitHub in the page header to submit, or download a request for manual submission.';
  ids.disabled=reason.disabled=busy||done;
  confirm.disabled=busy||done||!login||!!problem;
  send.disabled=confirm.disabled||!confirm.checked;
  download.disabled=busy||!!problem;
  send.hidden=el('targetIQReview').hidden=el('targetIQAccount').hidden=done;
  el('targetIQResult').hidden=el('targetIQReset').hidden=!done;
  if(!busy&&!done)report(problem||'Ready for review. Submit to GitHub to start the run.',!!problem&&(unique.size>=4&&!!note||selected.length!==unique.size));
 }
 function edited(){
  requestId=null;confirm.checked=false;refresh();
 }
 function request(){
  if(!globalThis.crypto?.randomUUID)throw new Error('Open the HTTPS candidate page in a current browser.');
  requestId??=globalThis.crypto.randomUUID();
  return targetIQRequest(record,targetIQIds(ids.value),reason.value,requestId);
 }
 function open(){refresh();if(!dialog.open)dialog.showModal()}
 ids.oninput=reason.oninput=edited;
 confirm.onchange=refresh;
 auth?.subscribe(()=>{confirm.checked=false;refresh()});
 button.onclick=open;
 el('targetIQClose').onclick=()=>dialog.close();
 el('targetIQReset').onclick=()=>{done=false;ids.value=reason.value='';edited();ids.focus()};
 download.onclick=()=>{
  try{
   const value=request(),name=value.request_id+'.json';
   save(name,JSON.stringify(value,null,2)+'\n','application/json');
   if(!done)report('To start the run manually, commit this file to dev at .github/requests/target-iq/'+record.name+'/'+name);
  }catch(error){report(error.message,true)}
 };
 send.onclick=async()=>{
  if(busy||done||send.disabled||!confirm.checked)return;
  busy=true;refresh();report('Checking the current candidate and submitting your request…');
  try{
   const value=request(),result=await client.submitTargetIQ(value.accessions,value.reason,value.request_id);
   done=true;el('targetIQCommit').href=result.url;
   el('targetIQArtifact').textContent='target-iq-'+value.request_id;
   report(result.recovered?'GitHub already has this request.':'GitHub received your request.');
  }catch(error){
   busy=false;refresh();report(error.message,true);return;
  }
  busy=false;refresh();
 };
 return {
  attach(win){
   const ticket=getTicket(),details=win.scanChanges;
   if(typeof details!=='function')return;
   win.scanChanges=(React,node)=>{
    const panel=details(React,node);
    const add=()=>{
     if(ticket!==getTicket())return;
     open();
     if(done||busy)return;
     const branch=targetIQTips(getRecord().json.tree,node.name);
     const selected=new Set([...targetIQIds(ids.value),...branch]);
     if(!branch.size){report('This branch is unavailable. Select a branch in the current tree.',true);return}
     if(selected.size>200){
      report('The selection would contain '+selected.size+' tips. Choose a smaller clade or edit the list.',true);return;
     }
     ids.value=[...selected].join('\n');edited();
    };
    const action=React.createElement('button',{type:'button',className:'scan-edit-genotype',onClick:add},
     node.children?.length?'Add clade to IQ-TREE':'Add tip to IQ-TREE');
    return React.cloneElement(panel,{},action,...panel.props.children);
   };
  }
 };
}
