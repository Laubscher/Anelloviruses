'use strict';
const orf1Evidence = (() => {
 function node(parent,tag,content,cls){
  const e=document.createElement(tag);
  if(cls)e.className=cls;
  if(content!=null)e.textContent=content;
  parent.append(e);return e;
 }
 function action(p,text,fn,cls){
  const b=node(p,'button',text,cls);b.type='button';b.onclick=fn;return b;
 }
 function accession(p,acc){
  const a=node(p,'a',acc);
  a.href='https://www.ncbi.nlm.nih.gov/nuccore/'+encodeURIComponent(acc);
  a.target='_blank';a.rel='noopener noreferrer';return a;
 }
 const n=x=>x.toLocaleString('en-US');
 const pct=v=>v.identity==null?'—':Number(v.identity).toFixed(2)+'% NT';
 const direct=v=>v.identity_method==='2026-12-23-nt-direct1';
 const ranked=row=>[...row.identities].sort((a,b)=>(b.identity??-1)-(a.identity??-1));
 const name=v=>v.species||v.genus||'Unknown species';
 function project(comparisons,mode){
  const pairs=comparisons.map(v=>v.alignment[mode]);
  const query=pairs[0][0].replaceAll('-','');
  const widths=Array(query.length+1).fill(0);
  const aligned=pairs.map(([a,b])=>{
   if(a.length!==b.length||a.replaceAll('-','')!==query)throw Error('Mismatched query in alignment.');
   const gaps=new Map(),bases=[];
   for(let i=0;i<a.length;i++){
    if(a[i]!=='-'){bases.push(b[i]);continue}
    const k=bases.length;
    gaps.set(k,(gaps.get(k)||'')+b[i]);
    widths[k]=Math.max(widths[k],gaps.get(k).length);
   }
   return [gaps,bases];
  });
  return [[new Map(),query],...aligned].map(([gaps,seq])=>
   widths.map((w,i)=>(gaps.get(i)||'').padEnd(w,'-')+(seq[i]||'')).join(''));
 }
 function fasta(rows,tracks,mode){
  return tracks.map((seq,i)=>'>'+rows[i].key+' '+rows[i].label+' ORF1 '+mode.toUpperCase()+'\n'+seq.match(/.{1,80}/g).join('\n')+'\n').join('');
 }
 function viewer(root,row,focus){
  root.classList.add('orfView');
  const all=ranked(row),valid=all.filter(v=>v.alignment);
  if(!valid.length)return;
  const available=all.slice(0,3).filter(v=>v.alignment);
  const bar=node(root,'div',null,'orfBar');
  const modes=node(bar,'div',null,'orfModes');
  const nt=action(modes,'Nucleotides (NT)',()=>switchMode('nt'));
  const aa=action(modes,'Amino acids (AA)',()=>switchMode('aa'));
  const select=node(bar,'select');select.setAttribute('aria-label','References');
  const option=(v,label)=>{const item=node(select,'option',label);item.value=v};
  if(available.length)option('top','Top '+available.length+' by NT identity');
  if(valid.length>available.length)option('all','All '+valid.length+' available');
  for(const v of valid)option(v.reference,v.reference+' / '+name(v));
  if(focus)select.value=focus;
  const check=node(bar,'label',null,'orfDots'),dots=node(check,'input');dots.type='checkbox';
  check.append('Dots for matches');
  action(bar,'Download FASTA',()=>{
   const a=document.createElement('a');
   a.download=row.accession+'-ORF1-'+select.value+'-'+mode.toUpperCase()+'.fasta';
   const url=URL.createObjectURL(new Blob([fasta(labels,seqs,mode)],{type:'text/plain'}));
   a.href=url;document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1500);
  },'orfExport');
  const info=node(root,'div',null,'orfInfo'),legend=node(info,'div',null,'orfLegend');
  node(legend,'span','Match','match');node(legend,'span','Difference','diff');node(legend,'span','Gap','gap');
  const stats=node(info,'span',null,'orfStats');
  const position=node(info,'form',null,'orfJump');
  const label=node(position,'label'),go=node(position,'input');go.type='number';go.min='1';go.value='1';
  label.append(go);const move=node(position,'button','Go');move.type='submit';
  const panel=node(root,'div',null,'orfPanel');panel.tabIndex=0;panel.setAttribute('aria-label','ORF1 alignment');
  const foot=node(root,'p',null,'orfNote');
  const narrowLayout=()=>getComputedStyle(panel).getPropertyValue('--orfCompact').trim()==='1';
  let mode='nt',labels=[],seqs=[],stride=60;
  function switchMode(next){
   if(next===mode)return;
   const current=Number(go.value)||1;
   go.value=next==='aa'?Math.ceil(current/3):current*3-2;
   mode=next;render();if(+go.value>1)jump();
  }
  function jump(){
   const col=Array.from(seqs[0].matchAll(/[^-]/g))[Number(go.value)-1]?.index;
   if(col==null)return;
   const block=panel.children[Math.floor(col/stride)];
   panel.scrollTop=block.offsetTop;
   for(const old of panel.querySelectorAll('.chosen'))old.classList.remove('chosen');
   block.querySelectorAll('.orfLetters').forEach(line=>line.children[col%stride]?.classList.add('chosen'));
  }
  position.onsubmit=e=>{e.preventDefault();jump()};
  function render(){
   const choices=select.value==='top'?available:select.value==='all'?valid:valid.filter(v=>v.reference===select.value);
   seqs=project(choices,mode);
   const unit=mode==='aa'?'aa':'nt';
   const size=seqs[0].replaceAll('-','').length;
   labels=[{key:row.version||row.accession,label:(row.current?.species||'Unclassified').replaceAll('_',' '),sub:'Query'},
            ...choices.map(v=>({key:v.reference,label:name(v),sub:pct(v)}))];
   nt.setAttribute('aria-pressed',mode==='nt');aa.setAttribute('aria-pressed',mode==='aa');
   stats.textContent=n(size)+' '+unit+' in query / '+n(seqs[0].length)+' alignment columns';
   go.max=size;go.value=Math.min(size,Math.max(1,+go.value||1));
   go.setAttribute('aria-label','Query position in '+unit);
   label.replaceChildren('Query '+unit+' ',go);
   foot.textContent='Ranked by ORF1 nucleotide identity among the guide references. Percentages stay in NT in both views. '+(mode==='aa'?'The protein view excludes the stop codon. ':'The nucleotide view includes the stop codon. ')+
     (choices.some(direct)?'Direct nucleotide alignments and amino acid alignments are independent. ':'')+
     (choices.length>1?'Independent pairwise alignments share the query coordinates. Extra gaps place insertions side by side. ':'')+
     'Positions start at 1 on each sequence.';
   panel.replaceChildren();panel.scrollTop=0;
   const narrow=narrowLayout(), group=mode==='aa'?10:3;
   stride=narrow?(mode==='aa'?20:21):(mode==='aa'?70:66);
   const counters=Array(seqs.length).fill(0);
   for(let start=0;start<seqs[0].length;start+=stride){
    const block=node(panel,'div',null,'orfBlock');
    node(block,'div','Columns '+n(start+1)+'–'+n(Math.min(start+stride,seqs[0].length)), 'orfCols');
    for(let j=0;j<seqs.length;j++){
     const line=node(block,'div',null,'orfLine'+(j?'':' orfQuery'));
     const key=node(line,'div',null,'orfKey');
     accession(key,labels[j].key);node(key,'strong',labels[j].sub);
     node(key,'em',labels[j].label);
     const piece=seqs[j].slice(start,start+stride);
     const bases=piece.replaceAll('-','').length;
     node(line,'span',bases?n(counters[j]+1):'–','orfPos');
     const letters=node(line,'div',null,'orfLetters');
     for(let k=0;k<piece.length;k++){
      const c=piece[k],q=seqs[0][start+k],same=c===q&&c!=='-';
      const style=c==='-'?'gap':!j?'query':same?'match':'diff';
      const cell=node(letters,'span',j&&same&&dots.checked?'.':c,style);
      if(k&&k%group===0)cell.classList.add('break');
      if(c!=='-')counters[j]++;
      cell.title=labels[j].key+'   '+(c==='-'?'Gap':unit+' '+counters[j]+'   '+c)+'   /   Column '+n(start+k+1);
     }
     node(line,'span',bases?n(counters[j]):'–','orfPos end');
    }
   }
  }
  select.onchange=()=>{go.value=1;render()};dots.onchange=()=>{const top=panel.scrollTop;render();panel.scrollTop=top};
  render();
  let wasNarrow=narrowLayout();
  if(typeof ResizeObserver!=='undefined'){
   const observer=new ResizeObserver(()=>{
    const small=narrowLayout();
    if(small!==wasNarrow&&panel.clientWidth){wasNarrow=small;render()}
   });
   observer.observe(panel);
   root.closest('dialog')?.addEventListener('close',()=>observer.disconnect(),{once:true});
  }
 }
 function open(row,focus){
  const dlg=node(document.body,'dialog',null,'orfDialog');
  dlg.setAttribute('aria-label','ORF1 alignments for '+row.version);
  const head=node(dlg,'div',null,'orfHead');
  node(head,'h2',row.version+' / ORF1 alignments');
  action(head,'Close',()=>dlg.close());
  dlg.addEventListener('close',()=>dlg.remove(),{once:true});
  dlg.showModal();viewer(node(dlg,'div'),row,focus);
 }
 function list(root,row,standalone=false){
  const all=ranked(row);
  if(!all.length){node(root,'p','No comparison available.');return}
  const intro=node(root,'div',null,'orfIntro');
  const mixed=all.some(direct)&&!all.every(direct);
  const method=mixed?'Direct NT uses all alignment columns. Protein-guided NT uses the longer ORF1 length.':
   all.every(direct)?'Direct nucleotide identity uses identical bases divided by all alignment columns, including gaps.':
   'Protein-guided nucleotide identity uses identical bases divided by the length of the longer ORF1.';
  node(intro,'p',method+' The stop codon is included. References come from the NT and AA guides.');
  if(all.some(v=>!v.alignment))node(root,'p','Alignments are available only when the current catalogue sequence reproduces the recorded nucleotide count.','orfNote');
  if(!standalone&&all.some(v=>v.alignment))action(intro,'View alignments',()=>open(row),'primary compact');
  for(const v of all){
   const item=node(root,'div',null,'orfPair');
   accession(item,v.reference);
   node(item,'em',name(v)+(mixed?(direct(v)?' - Direct NT':' - Protein-guided NT'):''));
   if(Number.isInteger(v.matches)&&v.denominator)node(item,'span',n(v.matches)+' / '+n(v.denominator)+' nt');
   node(item,'strong',pct(v));
   if(v.alignment)action(item,'Align',()=>open(row,v.reference),'compact');
  }
 }
 return {project,fasta,viewer,list};
})();
