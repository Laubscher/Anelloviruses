'use strict';
function createGitHubSession(options={}){
 const origin='https://laubscher.github.io',key='scanellome:github:Laubscher/Anelloviruses:session:v1';
 const win=options.window||globalThis,request=options.fetch||globalThis.fetch.bind(globalThis);
 if(win.location.origin!==origin||!win.location.pathname.startsWith('/Anelloviruses/candidates/')){
  throw new Error('Open the current SCANellome Candidates website to connect.');
 }
 let storage=null,storageWorks=true;
 try{storage=Object.hasOwn(options,'storage')?options.storage:win.sessionStorage;if(!storage)storageWorks=false}catch{storageWorks=false}
 const listeners=new Set();
 let token='',login='',epoch=0,pending=null,remembered=false;
 const notify=()=>{for(const fn of listeners){try{fn()}catch{}}};
 const validToken=value=>typeof value==='string'&&/^(?:github_pat_|ghp_)[A-Za-z0-9_]{20,500}$/.test(value);
 function removeStored(){
  remembered=false;
  try{if(!storage)return false;storage.removeItem(key);return true}catch{storageWorks=false;return false}
 }
 function clearMemory(){
  epoch++;token='';login='';pending?.abort();pending=null;notify();
 }
 function disconnect(){const cleared=removeStored();clearMemory();return cleared}
 function suspend(){clearMemory()}
 function savedMatches(raw){
  try{return storage?.getItem(key)===raw}catch{storageWorks=false;return false}
 }
 async function authenticate(value,saved=null){
  clearMemory();const current=epoch;
  if(!saved)removeStored();
  const controller=new AbortController();pending=controller;
  const timer=win.setTimeout(()=>controller.abort(),30000);
  async function call(url){
   let response;
   try{response=await request(url,{headers:{Accept:'application/vnd.github+json','X-GitHub-Api-Version':'2026-03-10',
    Authorization:'Bearer '+value},credentials:'omit',redirect:'error',cache:'no-store',referrerPolicy:'no-referrer',signal:controller.signal})}catch{throw new Error('GitHub could not verify this connection. Try again.')}
   if(current!==epoch)throw new Error('GitHub connection was cancelled.');
   if(response.status===401)throw new Error('This GitHub token has expired or is invalid. Connect again with a valid token.');
   if(!response.ok)throw new Error('GitHub refused this connection. Check access to Laubscher/Anelloviruses and Contents write permission.');
   try{return await response.json()}catch{throw new Error('GitHub returned an unreadable response. Try again.')}
  }
  try{
   const user=await call('https://api.github.com/user');
   if(current!==epoch)throw new Error('GitHub connection was cancelled.');
   const repo=await call('https://api.github.com/repos/Laubscher/Anelloviruses');
   if(current!==epoch)throw new Error('GitHub connection was cancelled.');
   if(typeof user?.login!=='string'||!/^[A-Za-z0-9](?:[A-Za-z0-9-]{0,37}[A-Za-z0-9])?$/.test(user.login)||
      repo?.full_name!=='Laubscher/Anelloviruses'||repo.permissions?.push!==true){
    throw new Error('This GitHub account cannot edit Laubscher/Anelloviruses.');
   }
   // Revalidation must never write a token back after a sign-out in another frame.
   if(saved&&!savedMatches(saved))throw new Error('The saved GitHub connection changed.');
   remembered=!!saved;
   if(storageWorks&&!saved){
    try{storage.setItem(key,JSON.stringify({token:value}));remembered=true}catch{storageWorks=false;removeStored()}
   }
   token=value;login=user.login;notify();return login;
  }catch(error){
   if(current!==epoch)throw new Error('GitHub connection was cancelled.');
   if(!saved||savedMatches(saved))removeStored();
   token='';login='';notify();
   if(error?.name==='AbortError'||error instanceof TypeError)throw new Error('GitHub could not verify this connection. Try again.');
   throw error;
  }finally{
   win.clearTimeout(timer);
   if(pending===controller)pending=null;
  }
 }
 return {
  account:()=>login,
  credential:()=>token,
  remembered:()=>remembered,
  storageAvailable:()=>storageWorks,
  sessionChanged:event=>storageWorks&&event.storageArea===storage&&(event.key===key||event.key===null)
   &&savedMatches(event.newValue),
  disconnect,suspend,
  async connect(value){
   const candidate=typeof value==='string'?value.trim():'';
   if(!validToken(candidate)){disconnect();throw new Error('Enter a GitHub personal access token for Laubscher/Anelloviruses.')}
   return authenticate(candidate);
  },
  async restore(){
   clearMemory();remembered=false;
   let saved;
   try{saved=storage?.getItem(key)}catch{storageWorks=false;return ''}
   if(!saved)return '';
   if(saved.length>1024){removeStored();return ''}
   let candidate;
   try{const data=JSON.parse(saved);candidate=data.token}catch{removeStored();return ''}
   if(!validToken(candidate)){removeStored();return ''}
   return authenticate(candidate,saved);
  },
  subscribe(fn){listeners.add(fn);return ()=>listeners.delete(fn)}
 };
}

function mountGitHubAuth({el,publicPage}){
 const signIn=el('githubSignIn'),signOut=el('githubSignOut'),account=el('githubAccount'),status=el('githubStatus');
 if(!signIn||!signOut||!account||!status)return null;
 let session,busy=false,previous='',operation=0;
 try{
  if(publicPage!==true)throw new Error('Open the current Candidates website to connect.');
  session=createGitHubSession();
 }catch(error){signIn.disabled=true;status.textContent=error.message;return null}
 const dialog=document.createElement('dialog');dialog.id='githubConnectionDialog';
 dialog.setAttribute('aria-labelledby','githubConnectionTitle');
 dialog.innerHTML='<div class="top"><h2 id="githubConnectionTitle">GitHub connection</h2><button id="githubConnectionClose" type="button" aria-label="Close">Close</button></div>'+
  '<div class="content"><p>Only accounts with write access to Laubscher/Anelloviruses can save changes.</p>'+
  '<form id="githubConnectionForm"><label for="githubToken">Fine-grained GitHub token</label><input id="githubToken" type="password" autocomplete="off" spellcheck="false" required>'+
  '<p class="hint"><a href="https://github.com/settings/personal-access-tokens/new" target="_blank" rel="noopener noreferrer">Create a fine-grained token</a>. Select only Laubscher/Anelloviruses and set Contents to Read and write. Metadata read access is included.</p>'+
  '<p class="hint">The token is remembered in this tab for reloads and navigation between candidates. Disconnect to erase it. It is not saved in the database or viewer downloads.</p>'+
  '<p id="githubConnectionStatus" role="status" aria-live="polite"></p><button id="githubConnect" type="submit">Connect</button></form></div>';
 document.body.append(dialog);
 const input=el('githubToken'),connect=el('githubConnect'),connectionStatus=el('githubConnectionStatus');
 function controls(){
  const login=session.account();
  if(previous&&!login)status.textContent='Connection ended. Connect again to edit.';
  previous=login;account.textContent=login?'Connected as '+login:'Public view';
  signIn.hidden=!!login;signIn.disabled=busy;signOut.hidden=!login;
  input.disabled=busy;connect.disabled=busy;
 }
 function connectedMessage(){
  return session.remembered()?'Connected for this tab. You can browse other candidates without entering the token again.':
   'Connected for this page only. Browser session storage is unavailable.';
 }
 session.subscribe(controls);
 signIn.onclick=()=>{connectionStatus.textContent='';dialog.showModal();input.focus()};
 el('githubConnectionClose').onclick=()=>{if(busy)session.disconnect();dialog.close()};
 dialog.addEventListener('cancel',()=>{if(busy)session.disconnect()});
 dialog.addEventListener('close',()=>{input.value=''});
 el('githubConnectionForm').onsubmit=async event=>{
  event.preventDefault();if(busy)return;
  const value=input.value;input.value='';const active=++operation;busy=true;controls();connectionStatus.textContent='Checking GitHub repository access...';
  try{
   await session.connect(value);if(active!==operation)return;status.textContent=connectedMessage();dialog.close();
  }catch(error){if(active===operation){connectionStatus.textContent=error.message;status.textContent=error.message}}
  finally{if(active===operation){busy=false;controls()}}
 };
 signOut.onclick=()=>{const cleared=session.disconnect();status.textContent=cleared?'Disconnected. The saved token has been erased from this tab.':'Disconnected from this page. Browser session storage could not be cleared.'};
 async function restore(){
  if(busy)return;
  const active=++operation;busy=true;controls();status.textContent='Checking the saved GitHub connection...';
  try{
   const login=await session.restore();if(active!==operation)return;
   status.textContent=login?connectedMessage():session.storageAvailable()?'':'Browser session storage is unavailable. Connect for this page only.';
  }catch(error){if(active===operation)status.textContent=error.message}
  finally{if(active===operation){busy=false;controls()}}
 }
 let suspended=false;
 addEventListener('storage',event=>{
  if(suspended||!session.sessionChanged(event))return;
  // A same-tab change supersedes any pending check. Restore reads the shared store.
  busy=false;
  if(dialog.open)dialog.close();
  restore();
 });
 addEventListener('pagehide',()=>{suspended=true;operation++;busy=false;input.value='';session.suspend()});
 addEventListener('pageshow',event=>{suspended=false;if(event.persisted)restore()});
 controls();restore();return session;
}
