'use strict';
// The candidate supplies the next number for each series.
function noHitProposals(context,group){
 const values=context.no_hit_next?.[group],prefix=context.genus+'-';
 if(!Object.hasOwn(context.no_hit_groups||{},group)||!Array.isArray(values)||!Array.isArray(context.no_hit_species))return [];
 return values.filter(name=>typeof name==='string'&&name.startsWith(prefix)&&
  /^[a-z][a-z0-9]{0,61}[0-9]$/.test(name.slice(prefix.length))&&
  !context.no_hit_species.some(taken=>taken.toLowerCase()===name.toLowerCase()));
}

function populateNoHitSpecies(context,group,proposedSpecies,hintBox){
 const labels=noHitProposals(context,group.value);
 proposedSpecies.replaceChildren();
 if(!labels.length)proposedSpecies.add(new Option(group.value?'No number available':'Choose a group first',''));
 else if(labels.length>1)proposedSpecies.add(new Option('Choose a species series',''));
 for(const label of labels)proposedSpecies.add(new Option(label,label));
 proposedSpecies.value=labels.length===1?labels[0]:'';
 const hint=!labels.length?'Select a group with an available species number.':
  labels.length===1?'The next species number is assigned automatically.':
  'Choose a series. Each option shows the next number in that series.';
 hintBox.textContent=hint+' The new species will be marked ICTV=False.';
}

function populateNoHitFields(context,group,host,warning){
 group.replaceChildren(new Option('Choose a group',''));
 let supported=false;
 for(const [folder,label] of Object.entries(context.no_hit_groups||{})){
  const available=noHitProposals(context,folder).length>0;
  const option=new Option(available?label:label+' (no number available)',folder);
  option.disabled=!available;
  group.add(option);
  supported||=available;
 }
 const hosts=Array.isArray(context.no_hit_hosts)?context.no_hit_hosts:[];
 host.replaceChildren(new Option('Choose a host',''));
 for(const label of hosts)host.add(new Option(label.replaceAll('_',' '),label));
 warning.textContent=!context.no_hit_next||!Array.isArray(context.no_hit_species)?
  'Species numbering is missing from this page. Reload the current candidate to assign a species.':
  !supported?'No species number is available for this candidate.':
  !hosts.length?'A verified host is required to assign a new species.':'';
 warning.hidden=!warning.textContent;
 return warning.hidden;
}

function validateNewSpecies(context,target){
 const [group,species,host,...extra]=typeof target==='string'?target.split('/'):[];
 if(!group||!Object.hasOwn(context.no_hit_groups||{},group))throw new Error('Choose a group.');
 const proposed=noHitProposals(context,group);
 if(!proposed.length)throw new Error('No species number is available for this group. Reload the current candidate.');
 if(!proposed.includes(species))throw new Error('Choose one of the proposed species for this group.');
 if(extra.length||!host||!Array.isArray(context.no_hit_hosts)||!context.no_hit_hosts.includes(host))throw new Error('Choose a host.');
}

function readReviewSequence(text,accession){
 let value=text.trim();
 if(value.startsWith('>')){
  const header=value.split(/[\r\n]/,1)[0];
  const key=header.slice(1).trim().split(/[\s,]/,1)[0];
  if(key!==accession&&key.replace(/\.\d+$/,'')!==accession)throw new Error('The FASTA header must identify '+accession+'.');
  value=value.slice(header.length);
 }
 if(value.includes('>'))throw new Error('Paste only one FASTA record.');
 value=value.replace(/\s/g,'');
 if(!/^[ACGTRYSWKMBDHVN]+$/i.test(value))throw new Error('Enter an ORF1 using IUPAC DNA letters.');
 return value.toUpperCase();
}

function reviewTranslation(seq){
 const bases='TCAG',code='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
 const dna={A:'A',C:'C',G:'G',T:'T',R:'AG',Y:'CT',S:'GC',W:'AT',K:'GT',M:'AC',B:'CGT',D:'AGT',H:'ACT',V:'ACG',N:'ACGT'};
 let aa='',possible=0;
 for(let i=0;i+2<seq.length;i+=3){
  const options=new Set();
  for(const x of dna[seq[i]])for(const y of dna[seq[i+1]])for(const z of dna[seq[i+2]]){
   options.add(code[16*bases.indexOf(x)+4*bases.indexOf(y)+bases.indexOf(z)]);
  }
  if(!possible&&options.has('*')&&i+3<seq.length)possible=i/3+1;
  aa+=options.size===1?[...options][0]:'X';
 }
 return {aa,possible};
}

function checkReviewEdit(context,edit){
 const {review_id:id,sequence_sha256:hash,sequence:seq}=edit;
 const record=context.review_edits?.[id];
 if(typeof id!=='string'||!/^[a-f0-9]{64}$/.test(id)||!record||
    !(record.acc===context.review_removals?.[id]||reviewAssignment(context,record.acc,id))||
    typeof hash!=='string'||!/^[a-f0-9]{64}$/.test(hash)||hash!==record.digest){
  throw new Error('Reload the current review and check the original sequence.');
 }
 if(record.needs_host){
  if(!Array.isArray(context.edit_hosts)||!context.edit_hosts.includes(edit.host)){
   throw new Error('Check the source and choose a host.');
  }
 }else if(Object.hasOwn(edit,'host'))throw new Error('This correction cannot change the host.');
 return reviewChecks(record.original,seq);
}

function reviewChecks(original,seq){
 if(typeof seq!=='string'||!/^[ACGTRYSWKMBDHVN]+$/.test(seq))throw new Error('Enter an ORF1 using IUPAC DNA letters.');
 if(seq===original)throw new Error('The sequence is unchanged.');
 if(seq.length<1800||seq.length>12000)throw new Error('The sequence must contain 1,800 to 12,000 nucleotides.');
 if(seq.length%3)throw new Error('The sequence ends with an incomplete codon.');
 if(!/^(ATG|ACG)/.test(seq))throw new Error('The start codon is invalid.');
 if(!/(TAA|TAG|TGA)$/.test(seq))throw new Error('A complete terminal stop is required.');
 const ambiguity=seq.replace(/[ACGT]/g,'').length;
 if(ambiguity*200>seq.length)throw new Error('More than 0.5% of nucleotides are ambiguous.');
 const {aa,possible}=reviewTranslation(seq);
 if(possible)throw new Error('Internal '+(aa[possible-1]==='*'?'stop':'possible stop')+' at codon '+possible+'.');
 return {aa,ambiguity};
}

function reviewNoteValid(note){
 return typeof note==='string'&&note.trim()!==''&&[...note].length<=300&&!/[\x00-\x1f\x7f-\x9f\u2028\u2029]/.test(note);
}

function assignmentAccession(context,id){
 const acc=context.cases?.[id]?.accession??Object.keys(context.no_hits||{}).find(key=>context.no_hits[key]===id);
 if(!reviewAssignment(context,acc,id))throw new Error('Choose one open assignment.');
 return acc;
}

function curationSelection(context,selection){
 const {action}=selection;
 const monitor=Object.hasOwn(selection,'monitor');
 if(monitor&&(selection.monitor!==true||!['accept_review','release'].includes(action))){
  throw new Error('Only a validation can request monitoring.');
 }
 const tracking=monitor?{monitor:true}:{};
 if(Object.hasOwn(selection,'revisions')){
  const rows=selection.revisions,choices=context.start_choices||{},seen=new Set();
  if(action!=='revise_start'||!Array.isArray(rows)||!rows.length||rows.length>100||
     Object.keys(selection).some(k=>k!=='action'&&k!=='revisions')){
   throw new Error('Choose 1 to 100 ORF1 start revisions in a separate request.');
  }
  const revisions=Array.from(rows,row=>{
   if(!row||typeof row!=='object'||Array.isArray(row)||
      Object.keys(row).some(k=>!['accession','start_nt','sequence_sha256'].includes(k))){
    throw new Error('Only ORF1 start revisions are allowed in this request.');
   }
   const {accession,start_nt,sequence_sha256}=row;
   if(typeof accession!=='string'||!/^[A-Za-z0-9][A-Za-z0-9_.-]{0,95}$/.test(accession)||
      !Object.hasOwn(choices,accession)||seen.has(accession))throw new Error('Choose each eligible accession only once.');
   seen.add(accession);
   const source=choices[accession];
   if(typeof sequence_sha256!=='string'||!/^[a-f0-9]{64}$/.test(sequence_sha256)||source?.sequence_sha256!==sequence_sha256||
      !Number.isSafeInteger(start_nt)||start_nt<=1||(start_nt-1)%3||!Array.isArray(source.positions)||!source.positions.includes(start_nt)){
    throw new Error('Check the original ORF1 and selected start for '+accession+'.');
   }
   return {accession,start_nt,sequence_sha256};
  });
  return {action,revisions};
 }
 if(action==='review_batch'){
  const {decisions,confirm_representatives,ignore_accessions:ignored=[]}=selection;
  if(!Array.isArray(decisions)||!decisions.length||!Array.isArray(ignored)||decisions.length+ignored.length>100||
     (Object.hasOwn(selection,'ignore_accessions')&&!ignored.length)||
     Object.keys(selection).some(k=>!['action','decisions','confirm_representatives','ignore_accessions'].includes(k))){
   throw new Error('Choose 1 to 100 review decisions.');
  }
  const seen=new Set(),reps=[],proposals=new Set();
  for(const acc of ignored){
   if(typeof acc!=='string'||!/^[A-Za-z0-9][A-Za-z0-9_.-]{0,95}$/.test(acc)||
      !context.ignorable?.has(acc)||seen.has(acc))throw new Error('Choose each open accession only once.');
   seen.add(acc);
  }
  const changes=Array.from(decisions,item=>{
   if(!item||!['accept_review','exclude','release'].includes(item.action))throw new Error('Choose validation, assignment or exclusion.');
   const id=item.review_id,excluded=item.action==='exclude';
   if(excluded&&(item.species!==''||Object.keys(item).some(k=>!['action','review_id','species'].includes(k)))){
    throw new Error('Choose one eligible accession for exclusion.');
   }
   const value=curationSelection(context,item);
   const acc=item.action==='release'?assignmentAccession(context,id):
             excluded?context.review_removals?.[id]:context.accept_reviews[id].acc;
   if(item.action==='release'&&Object.hasOwn(context.no_hits||{},acc)){
    const name=value.species.split('/')[1];
    if(proposals.has(name))throw new Error('Choose a distinct new species for each no-hit assignment.');
    proposals.add(name);
   }
   if(typeof acc!=='string'||!acc||seen.has(acc))throw new Error('Choose each eligible review only once.');
   seen.add(acc);
   if(Object.hasOwn(context.review_representatives||{},id)){
    if(context.review_representatives[id]!==acc)throw new Error('Representative changed. Reload Review.');
    reps.push(acc);
   }
   return value;
  });
  reps.sort();
  if(reps.length?(!Array.isArray(confirm_representatives)||reps.length!==confirm_representatives.length||
     reps.some((acc,i)=>confirm_representatives[i]!==acc)):Object.hasOwn(selection,'confirm_representatives')){
   throw new Error('Confirm the selected representatives.');
  }
  return {action,decisions:changes,...(ignored.length?{ignore_accessions:[...ignored].sort()}:{}),...(reps.length?{confirm_representatives:reps}:{})};
 }
 if(action==='recheck'){
  const ids=selection.review_ids;
  if(Object.keys(selection).some(key=>key!=='action'&&key!=='review_ids')||
     !Array.isArray(ids)||!ids.length||ids.length>100||new Set(ids).size!==ids.length){
   throw new Error('Choose 1 to 100 distinct reviews to recheck.');
  }
  for(const id of ids){
   if(typeof id!=='string'||!/^[a-f0-9]{64}$/.test(id)||!Object.hasOwn(context.rechecks||{},id)||
      !context.rechecks[id])throw new Error('Choose an eligible record from the current review.');
  }
  if(new Set(ids.map(id=>context.rechecks[id])).size!==ids.length)throw new Error('Select each accession only once.');
  return {action,review_ids:[...ids].sort()};
 }
 if(action==='accept_review'){
  const {review_id,host}=selection,record=context.accept_reviews?.[review_id];
  if(typeof review_id!=='string'||!/^[a-f0-9]{64}$/.test(review_id)||!record?.acc||
     (monitor&&record.monitored&&!record.attention)||
     Object.keys(selection).some(key=>!['action','review_id','host','monitor'].includes(key))){
   throw new Error('Choose one eligible review to validate.');
  }
  if(record.needs_host){
   if(!host||!Array.isArray(context.edit_hosts)||!context.edit_hosts.includes(host)){
    throw new Error('Check the source and choose a host.');
   }
  }else if(Object.hasOwn(selection,'host'))throw new Error('This review already has a host.');
  return {action,review_id,...(record.needs_host?{host}:{}),...tracking};
 }
 if(action==='correct_orf1'){
  const {review_id,sequence_sha256,sequence,note}=selection;
  if(Object.keys(selection).some(key=>!['action','review_id','sequence_sha256','sequence','note','host'].includes(key))){
   throw new Error('Only one review can be edited at a time.');
  }
  checkReviewEdit(context,selection);
  if(!reviewNoteValid(note))throw new Error('Enter a single-line source or reason of up to 300 characters.');
  return {action,review_id,sequence_sha256,sequence,note:note.trim(),...(selection.host?{host:selection.host}:{})};
 }
 if(Object.hasOwn(selection,'review_ids')){
  const {review_ids:ids,species=''}=selection;
  if(action!=='exclude'||species!==''||Object.hasOwn(selection,'review_id')||Object.hasOwn(selection,'accessions')||
     !Array.isArray(ids)||ids.length<2||ids.length>100)throw new Error('Select 2 to 100 quality reviews.');
  const accessions=new Set();
  for(const id of ids){
   if(typeof id!=='string'||!/^[a-f0-9]{64}$/.test(id)||!Object.hasOwn(context.batch_removals||{},id)||
      context.batch_removals[id]!==context.review_removals?.[id])throw new Error('Choose eligible non-representative accessions.');
   accessions.add(context.batch_removals[id]);
  }
  if(accessions.size!==ids.length)throw new Error('Select each accession only once.');
  return {action,review_ids:[...ids].sort(),species};
 }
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
    !/^[a-f0-9]{64}$/.test(review_id))throw new Error('Select a held ORF1.');
 if(action==='release'&&Object.keys(selection).some(k=>!['action','review_id','species','monitor'].includes(k))){
  throw new Error('Choose one eligible assignment.');
 }
 if(Object.hasOwn(context.review_removals||{},review_id)){
  if(action!=='exclude'||species!=='')throw new Error('Only exclusion is available for this quality review.');
  return {action,review_id,species};
 }
 if(Object.values(context.no_hits||{}).includes(review_id)){
  if(action==='release')validateNewSpecies(context,species);
  else if(action!=='exclude'||species!=='')throw new Error('Choose exclusion or assign a new species.');
  return {action,review_id,species,...tracking};
 }
 if(!Object.hasOwn(context.cases,review_id))throw new Error('Select a held ORF1.');
 const item=context.cases[review_id];
 if(action==='release'){
  if(!['signal','no_signal'].includes(item.status))throw new Error('The analysis is incomplete. Run 3SEQ again before validation.');
  if(typeof species!=='string'||!species.startsWith(context.genus+'-')||!item.species.includes(species))throw new Error('Choose a matching species in this genus.');
 }else if(species!=='')throw new Error('Unexpected species for this action.');
 return {action,review_id,species,...tracking};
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
 const read=async label=>{
  const response=await readAlignment(record,label);
  return startAlignmentRow(await response.text(),key);
 };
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

function startInGroup(record){
 return record?.preview?.whole_tree===true&&!(record.fasta?.aa&&record.fasta?.codons);
}

function startCodons(nt,aa,grid,position,choose){
 const cells=document.createDocumentFragment();
 position.replaceChildren();
 for(let i=0;i<aa.length;i++){
  const start=i*3+1,codon=nt.slice(i*3,i*3+3);
  const choice=i===0||codon==='ATG'||codon==='ACG';
  const tile=document.createElement(choice?'button':'div');
  const label='NT '+start+' - '+codon+' - '+(aa[i]==='*'?'Stop':'AA '+(i+1)+' ('+aa[i]+')');
  tile.title=label;
  if(choice){
   position.add(new Option(label+(i===0?' - Original':''),String(start)));
   tile.type='button';tile.setAttribute('aria-label',label);
   tile.dataset.startNt=start;
   tile.onclick=()=>choose(start,false);
  }
  const number=document.createElement('small'),dna=document.createElement('span'),protein=document.createElement('strong');
  dna.textContent=codon;protein.textContent=aa[i];
  tile.append(number,dna,protein);cells.append(tile);
 }
 grid.replaceChildren(cells);
}

function markStart(grid,position,start,idx,scroll){
 position.value=String(start);
 const selected=grid.children[idx];
 Array.from(grid.children).forEach((tile,i)=>{
  tile.classList.toggle('trimmed',i<idx);
  if(tile.tagName==='BUTTON')tile.setAttribute('aria-pressed',i===idx);
 });
 if(scroll)grid.scrollTop+=selected.getBoundingClientRect().top-grid.getBoundingClientRect().top-grid.clientHeight/2;
}

function mountStartEditor({el,getRecord},changed){
 const accession=el('startAccession'),position=el('startPosition'),grid=el('startGrid');
 const reset=el('startUndo'),body=el('startBody'),loading=el('startLoading');
 const switches=el('startEditor').querySelectorAll('button[data-mode]');
 let source=null,serial=0,blocked=false,requested=null;
 function init(keys){
  if(startInGroup(getRecord())){
   el('startEditor').querySelector('.startControls').hidden=true;
   el('startEffect').hidden=true;
  }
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
  startCodons(nt,aa,grid,position,choose);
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
  markStart(grid,position,start,idx,scroll);
  const preview=el('startPreview'),heading=document.createElement('b');
  heading.textContent=(idx?'Proposed':'Original')+' start at NT '+start+' ('+codon+'), AA '+(idx+1)+' - '+(nt.length-start+1)+' nt'+(idx?' - '+(start-1)+' nt removed':'');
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
  el('startSpecies').textContent=key?label+(group&&group!=='NA'?' - Group '+group:''):'';
  const advisory=el('startAdvisory'),codon=record.curation_context.start_alerts?.[key];
  advisory.hidden=!codon;
  advisory.textContent=codon?codon+' is not listed as an ORF1 start for this species. Check the start position. The sequence remains eligible.':'';
  changed();
  if(!key)return;
  if(startInGroup(record)){
   const page=record.candidate_publication.groups?.find(item=>item.group===group);
   if(page?.status!=='current'||!/^[A-Z]+$/.test(group)||!/^[A-Za-z]+$/.test(record.name)){
    loading.textContent='The group tree for '+key+' is currently unavailable. Start editing requires its alignment.';
    return;
   }
   const link=document.createElement('a');
   link.href=record.name.toLowerCase()+'-'+group.toLowerCase()+'.html';
   if(codon)link.href+='?start_alert='+encodeURIComponent(key);
   if(record.molecule==='aa')link.href+=(codon?'&':'?')+'molecule=aa';
   link.textContent='open Group '+group;
   loading.replaceChildren('To edit the ORF1 start, ',link,codon?' for '+key+'.':' and select '+key+' there.');
   return;
  }
  try{
   const result=await startSource(record,key);
   if(serial!==ticket||getRecord()!==record)return;
   source=result;
   loading.hidden=true;
   render();
  }catch(error){
   if(serial!==ticket||getRecord()!==record)return;
   const retry=document.createElement('button');
   retry.type='button';retry.textContent='Retry';
   retry.onclick=()=>load(key);
   loading.hidden=false;loading.replaceChildren(error.message+' ',retry);
  }
 }
 switches.forEach(b=>b.onclick=()=>setMode(b.dataset.mode));
 accession.onchange=()=>load(accession.value);
 position.onchange=()=>choose(Number(position.value),true);
 reset.onclick=()=>choose(1,true);
 return {init,disabled,load,key:()=>accession.value,selection:()=>requested};
}

function reviewAssignment(context,key,id){
 if(!key||typeof id!=='string'||!/^[a-f0-9]{64}$/.test(id)||
    Object.hasOwn(context.eligible||{},key)||Object.hasOwn(context.review_removals||{},id))return '';
 const cases=context.cases||{},noHits=context.no_hits||{};
 const matches=Object.entries(cases).filter(([,item])=>item.accession===key);
 const used=Object.values(noHits).filter(value=>value===id).length;
 if(Object.hasOwn(noHits,key)){
  return !matches.length&&noHits[key]===id&&used===1&&!Object.hasOwn(cases,id)?'no_hit':'';
 }
 return !used&&matches.length===1&&matches[0][0]===id&&Array.isArray(cases[id].species)?'multiple_species':'';
}

function matchingSpecies(context,item){
 return (item?.species||[]).filter(label=>label.startsWith(context.genus+'-'));
}

function multipleTipCase(record,key){
 const preview=record.preview,context=record.curation_context;
 if(!key||!preview?.whole_tree||!Array.isArray(preview.multiple_species_accessions)||
    !preview.multiple_species_accessions.includes(key)||!context)return null;
 const id=Object.keys(context.cases).find(id=>context.cases[id].accession===key);
 return reviewAssignment(context,key,id)==='multiple_species'?id:null;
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
 const decision=el('noHitAction'),group=el('noHitGroup'),proposedSpecies=el('noHitSpecies'),host=el('noHitHost');
 const confirm=el('curationConfirm'),save=el('curationSave');
 const multipleAction=el('multipleAction'),validation=el('curationRecord'),monitor=el('curationMonitor');
 const byAccession=new Map();
 const picker=el('unclassifiedPicker'),review=el('unclassifiedDialog');
 const projected=new Set(online?Array.from(picker?.options||[],item=>item.value).filter(Boolean):[]);
 if(projected.size){
  const frame=el('unclassifiedFrame');
  picker.onchange=()=>{
   const key=picker.value;
   picker.value='';
   if(projected.has(key))open(key);
  };
  el('unclassifiedClose').onclick=()=>review.close();
  review.onclose=()=>frame.removeAttribute('src');
 }
 let noHit=null,multiple=null;
 let client,context,busy=false,locked=false,selection=null;
 const starts=mountStartEditor(options,()=>{if(action.value==='revise_start')showSelection()});
 const status=message=>{el('curationStatus').textContent=message};
 const values=()=>ids.value.split(/[\s,;]+/).filter(Boolean);
 function account(){
  const login=client?.account()||options.auth?.account();
  const connect=el('curationConnect');
  if(connect)connect.hidden=!!login||!options.auth;
  el('curationAccount').textContent=login?'Connected as '+login:'Connect GitHub to save your request.';
 }
 function controls(){
  starts.disabled(locked||busy);
  if(!online)return;
  for(const target of [action,ids,cases,species,decision,group,host,confirm,multipleAction,validation])target.disabled=locked||busy;
  if(multiple)action.disabled=cases.disabled=true;
  proposedSpecies.disabled=locked||busy||proposedSpecies.options.length<=1;
  confirm.disabled||=!selection;
  save.disabled=busy||locked||!client?.account()||!selection||!confirm.checked;
  monitor.disabled=save.disabled||monitor.hidden;
 }
 function startSaveHint(){
  if(action.value!=='revise_start'||locked||busy||startInGroup(getRecord())||noHit||multiple)return;
  status(!selection?'Choose a different start to prepare a request.':
    !client?.account()?'Connect GitHub to save the selected start.':
    !confirm.checked?'Tick the confirmation box before saving.':'Ready to save the selected start.');
 }
 function showSelection(){
  if(locked||busy)return;
  if(online)confirm.checked=false;
  const name=noHit?decision.value:multiple?multipleAction.value:action.value;
  const bulk=['withdraw','restore'].includes(name),reviewId=multiple||cases.value,item=context.cases[reviewId];
  const editing=name==='revise_start',checking=name==='accept_review';
  const reviewed=checking?context.accept_reviews?.[validation.value]:null;
  if(online){
   const validating=checking||name==='release',excluding=name==='exclude'||name==='withdraw';
   save.className=validating?'validate':excluding?'exclude':'';
   save.textContent=validating?'Validate':excluding?(bulk&&values().length>1?'Exclude selected':'Exclude'):'Save request to GitHub';
   monitor.hidden=!validating||!!(reviewed?.monitored&&!reviewed.attention);
   const help=el('curationMonitorHelp');
   help.hidden=!validating;
   help.textContent=reviewed?.monitored?
    'Validate ends monitoring.'+(reviewed.attention?' Choose Validate and monitor to keep watching it.':''):
    'Both options keep this accession. Monitoring checks for new alternatives on future updates.';
  }
  dialog.classList.toggle('start-mode',editing);
  el('curationTitle').textContent=multiple?'Multiple species - '+item.accession:
   noHit?'Review no hit - '+noHit:editing?'Edit ORF1 start':'Curate accessions';
  dialog.querySelector('.curationChoice').hidden=!online||!!noHit||!!multiple;
  el('curationCaseChoice').hidden=!!multiple;
  el('curationMultiple').hidden=!multiple;
  el('curationNoHit').hidden=!noHit;
  el('noHitAssign').hidden=name!=='release';
  el('startEditor').hidden=!editing;
  el('curationBatch').hidden=!bulk;
  el('curationHold').hidden=!!noHit||bulk||editing||checking;
  el('curationValidation').hidden=!checking;
  if(checking){
   el('curationValidationNote').textContent=!reviewed?'':reviewed.monitored?
    (reviewed.attention?'Monitored - new alternatives available.':'Monitored'):'Flagged for review';
   const link=el('curationRecordLink');
   link.hidden=!reviewed;
   if(reviewed)link.href='./'+context.genus.toLowerCase()+'/review.html#'+encodeURIComponent(reviewed.acc);
  }
  el('curationAssign').hidden=name!=='release';
  if(editing){
   if(!online){
    controls();return;
   }
   selection=null;
   if(startInGroup(getRecord())){
    el('curationApproval').textContent='Start edits are saved in the group tree.';
    status('Open the group tree to choose and save an ORF1 start.');
    controls();return;
   }
   const proposal=starts.selection();
   el('curationApproval').textContent='Confirm the proposed start';
   try{
    if(proposal){
     selection=curationSelection(context,proposal);
     el('curationApproval').textContent='Temporarily exclude '+selection.accessions[0]+' and reassess the ORF1 starting at NT '+selection.start_nt+' on the next update.';
    }
    startSaveHint();
   }catch(error){status(error.message)}
   controls();return;
  }
  if(bulk){
   const list=el('curationList');list.replaceChildren();
   if(name==='restore'){
    for(const key of context.withdrawn){
     const button=document.createElement('button');button.type='button';
     const chosen=values().includes(key);
     button.textContent=(chosen?'Deselect ':'Select ')+key;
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
  }else if(!noHit&&!checking&&item){
   const summary={signal:'Mosaic signal',no_signal:'No signal detected',incomplete:'Incomplete analysis'};
   el('curationNote').textContent='3SEQ - '+(summary[item.status]||'Unknown result')+
    (item.p!==''&&item.p!=null?' (adjusted p = '+item.p+')':'')+'\nMatches - '+item.species.join(', ');
  }
  selection=null;
  try{
   if(checking){
    if(!reviewed||byAccession.get(reviewed.acc)!==validation.value)throw new Error('Choose a review.');
    selection=curationSelection(context,{action:name,review_id:validation.value});
    el('curationApproval').textContent='I have reviewed '+reviewed.acc+' and approve it for the candidate.';
   }else if(noHit){
    if(!name)throw new Error('Choose an action for '+noHit+'.');
    const label=proposedSpecies.value;
    const target=name==='release'?[group.value,label,host.value].join('/'):'';
    selection=curationSelection(context,{action:name,review_id:context.no_hits[noHit],species:target});
    el('curationApproval').textContent=name==='exclude'?'Confirm exclusion of '+noHit+'.':
     'Assign '+noHit+' to '+label+' (new species, group '+context.no_hit_groups[group.value]+', host '+host.value+', ICTV=False).';
   }else{
    if(multiple&&!['release','exclude','rescreen'].includes(name))throw new Error('Choose an action for '+item.accession+'.');
    selection=curationSelection(context,bulk?{action:name,accessions:values()}:
      {action:name,review_id:reviewId,species:name==='release'?species.value:''});
    const verb={withdraw:'exclusion of',restore:'restoration of',rescreen:'a repeat 3SEQ analysis for',exclude:'exclusion of',release:'assignment of'};
    el('curationApproval').textContent='Confirm '+verb[name]+' '+(bulk?selection.accessions.join(', '):item.accession)+(name==='release'?' to '+selection.species:'')+'.';
   }
   status('');
  }catch(error){el('curationApproval').textContent='Confirm selection';status(error.message)}
  controls();
 }
 function refreshCase(){
  species.replaceChildren(new Option('Choose a species',''));
  for(const label of matchingSpecies(context,context.cases[multiple||cases.value]))species.add(new Option(label,label));
  showSelection();
 }
 function refreshProposals(){
  populateNoHitSpecies(context,group,proposedSpecies,el('noHitHint'));
 }
 function initNoHit(){
  decision.value='';
  el('noHitRelease').disabled=!populateNoHitFields(context,group,host,el('noHitUnavailable'));
  refreshProposals();
 }
 function reviewLinks(key){
  const panel=el(multiple?'curationMultiple':'curationNoHit');
  if(!panel.insertBefore)return;
  const url='./'+context.genus.toLowerCase()+'/review.html#';
  let links=panel.querySelector('.reviewLinks');
  if(!links){
   links=document.createElement('p');
   links.className='reviewLinks';
   panel.insertBefore(links,panel.querySelector('label'));
  }
  links.replaceChildren();
  for(const [target,label] of [['aa','AA alignment'],['edit','Edit ORF1']]){
   const link=document.createElement('a');
   link.textContent=label;
   link.href=url+target+'='+encodeURIComponent(key);
   link.target='_blank';link.rel='noopener noreferrer';
   if(links.childNodes.length)links.append(' - ');
   links.append(link);
  }
 }
 function startTips(record){
  const data=record.curation_context,keys=[],pending=[record.json.tree];
  while(pending.length){
   const node=pending.pop();
   if(node.children?.length)pending.push(...node.children);
   else if(Object.hasOwn(data.starts||{},node.name)&&Object.hasOwn(data.eligible,node.name))keys.push(node.name);
  }
  return keys.sort();
 }
 function initStartAlerts(requested){
  const picker=el('startAlertPicker'),record=getRecord(),alerts=record?.curation_context?.start_alerts;
  if(!picker||!alerts||!available())return;
  const keys=startTips(record).filter(key=>Object.hasOwn(alerts,key));
  if(!keys.length)return;
  picker.replaceChildren(new Option('⚠ ORF1 starts ('+keys.length+')',''));
  for(const key of keys)picker.add(new Option(key+' — '+alerts[key],key));
  picker.hidden=false;
  picker.onchange=()=>{
   const key=picker.value;
   picker.value='';
   if(keys.includes(key))open(key,true);
  };
  if(keys.includes(requested))open(requested,true);
 }
 function open(key,reviewStart=false){
  if(!available()||busy||review?.open)return;
  if(projected.has(key)){
   if(dialog.open)return;
   el('unclassifiedFrame').src='unclassified.html?accession='+encodeURIComponent(key)+'&embedded=1';
   review.showModal();
   return;
  }
  if(locked){dialog.showModal();return}
  const record=getRecord(),next=record.curation_context;
  if(context&&context.state_sha256!==next.state_sha256)return;
  const held=online&&key?multipleTipCase(record,key):null;
  if(key&&record.preview?.multiple_species_accessions?.includes(key)&&!held)return;
  if(key&&!held&&!Object.hasOwn(next.eligible,key)&&!(online&&Object.hasOwn(next.no_hits||{},key)))return;
  if(!context){
   context=next;
   if(online)client=annotations?.sharedClient()||createCandidateAnnotationClient(context,{curation:context,auth:options.auth});
   const keys=startTips(record);
   starts.init(keys);
   if(online){
    for(const [id,row] of Object.entries(context.accept_reviews||{})){
     if(!row.needs_host&&Object.hasOwn(context.eligible,row.acc)){
      byAccession.set(row.acc,byAccession.has(row.acc)?null:id);
     }
    }
    validation.add(new Option('Choose an accession',''));
    for(const key of [...byAccession.keys()].sort()){
     const id=byAccession.get(key);
     if(!id)continue;
     const row=context.accept_reviews[id];
     validation.add(new Option(key+(row.attention?' - Needs review':row.monitored?' - Monitored':''),id));
    }
   }
   el('curationTarget').textContent=record.name+' '+record.version+' - Candidate generation '+record.candidate_publication.generation;
   for(const [id,row] of Object.entries(context.cases).sort((a,b)=>a[1].accession.localeCompare(b[1].accession))){
    cases.add(new Option(row.accession+' - '+row.status.replaceAll('_',' '),id));
   }
   for(const option of action.options){
    if(option.value==='revise_start')option.disabled=!keys.length;
    else if(option.value==='accept_review')option.hidden=option.disabled=validation.options.length<2;
    else if(option.value==='restore')option.disabled=!context.withdrawn.length;
    else if(option.value!=='withdraw')option.disabled=!cases.options.length;
   }
   if(!online)action.value='revise_start';
   else if(cases.options.length)action.value='rescreen';
  }
  noHit=online&&key&&Object.hasOwn(context.no_hits||{},key)?key:null;
  multiple=held;
  validation.value=byAccession.get(key)||'';
  if(multiple){
   cases.value=multiple;
   multipleAction.value='';
   const item=context.cases[multiple];
   el('multipleRelease').disabled=!['signal','no_signal'].includes(item.status)||
    !matchingSpecies(context,item).length;
   el('multipleDetails').href='./'+context.genus.toLowerCase()+'/review.html#'+encodeURIComponent(key);
  }else if(noHit){
   initNoHit();
  }else if(reviewStart){
   action.value='revise_start';
   starts.load(key);
  }else if(validation.value){
   action.value='accept_review';
   ids.value='';
  }else if(key&&Object.hasOwn(context.starts||{},key)&&!(action.value==='withdraw'&&values().length)){
   action.value='revise_start';
   starts.load(key);
  }else if(key&&online){
   if(action.value!=='withdraw')ids.value='';
   action.value='withdraw';
   ids.value=[...new Set([...values(),key])].join(', ');
  }
  if(online){
   if(multiple||noHit)reviewLinks(key);
   account();
  }
  refreshCase();dialog.showModal();dialog.scrollTop=0;
 }
 function disconnect(){
  if(annotations)annotations.disconnect();else client?.disconnect();
  if(client){account();controls()}
 }
 function available(){
  const record=getRecord();
  const current=!!record?.curation_context&&record.candidate_publication?.status==='current'&&
   record.curation_context.state_sha256===record.candidate_publication.state_sha256&&
   (online||Object.keys(record.curation_context.starts||{}).length>0);
  if(picker)picker.hidden=!current||!projected.size;
  launch.hidden=!current;return current;
 }
 launch.onclick=()=>open();
 el('curationClose').onclick=()=>dialog.close();
 action.onchange=()=>{
  const current=values();
  const selected=!el('curationValidation').hidden?context.accept_reviews?.[validation.value]?.acc||'':
   !el('startEditor').hidden?starts.key():!el('curationBatch').hidden&&current.length===1?current[0]:'';
  ids.value=action.value==='withdraw'?selected:'';
  validation.value=action.value==='accept_review'?byAccession.get(selected)||'':'';
  if(action.value==='revise_start'&&starts.key()!==selected){
   starts.load(Object.hasOwn(context.starts||{},selected)?selected:'');
  }
  refreshCase();
 };
 cases.onchange=multipleAction.onchange=refreshCase;
 group.onchange=()=>{refreshProposals();showSelection()};
 decision.onchange=host.onchange=proposedSpecies.onchange=showSelection;
 ids.oninput=species.onchange=validation.onchange=showSelection;
 if(online){
  const connect=el('curationConnect');
  if(connect)connect.onclick=()=>el('githubSignIn')?.click();
  confirm.onchange=()=>{startSaveHint();controls()};
  options.auth?.subscribe(()=>{account();if(context)startSaveHint();controls()});
  async function submit(watch){
   if(locked||busy||!selection||!confirm.checked||(watch&&monitor.hidden))return;
   if(!available()||getRecord().curation_context.state_sha256!==context.state_sha256||
      (multiple&&multipleTipCase(getRecord(),context.cases[multiple].accession)!==multiple)){
    confirm.checked=false;controls();status('The candidate changed. Reload the current tree.');return;
   }
   busy=true;controls();status('Checking the candidate on GitHub...');
   try{
    const result=await client.submitCuration(watch?{...selection,monitor:true}:selection);
    locked=true;const link=el('curationCommit');link.href=result.url;link.hidden=false;
    status('Request saved. Reload the candidate after GitHub Actions finishes.');
   }catch(error){status(error.message)}finally{busy=false;controls()}
  }
  save.onclick=()=>submit(false);
  monitor.onclick=()=>submit(true);
  addEventListener('pagehide',()=>{if(options.auth)options.auth.suspend();else disconnect()});
 }
 addEventListener('message',event=>{
  const editProjectedHost=event.data?.type==='scanellome-edit-host'&&projected.has(event.data.accession);
  if(!reader||event.source!==reader.contentWindow||(!editProjectedHost&&event.data?.type!=='scanellome-curate')||event.data.name!==getName()||
     event.data.ticket!==getTicket()||typeof event.data.accession!=='string'||dialog.open)return;
  const key=event.data.accession,record=getRecord();
  if(!available())return;
  const stack=[record.json.tree];
  while(stack.length){
   const node=stack.pop();
   if(!node.children?.length&&node.name===key){open(key);return}
   stack.push(...(node.children||[]));
  }
 });
 return {available,open,initStartAlerts};
}
