"""One PAT connection is revalidated across same-tab candidate navigation."""
import json
from pathlib import Path
import shutil
import subprocess

import pytest

from test_annotation_ui import PRELUDE as ANNOTATION_PRELUDE

HERE = Path(__file__).parents[1] / "scanellome_db/visualization"


def run_node(code, annotation=False):
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    source = (HERE / "github_auth.js").read_text()
    if annotation:
        source += "\n" + (HERE / "annotation_client.js").read_text()
    result = subprocess.run(["node", "-e", source + "\n" + code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return json.loads(result.stdout)


PRELUDE = r"""
const assert=require('node:assert/strict');
const token='github_pat_'+'x'.repeat(40),key='scanellome:github:Laubscher/Anelloviruses:session:v1';
const entries=new Map(),timers=new Map(),calls=[];
let count=0,userStatus=200,repoStatus=200,push=true,fullName='Laubscher/Anelloviruses',login='curator';
const storage={getItem:k=>entries.get(k)||null,setItem(k,v){entries.set(k,v)},removeItem:k=>entries.delete(k)};
const win={location:{origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/alpha.html'},sessionStorage:storage,
 setTimeout(fn,delay){const id=++count;timers.set(id,{fn,delay});return id},clearTimeout:id=>timers.delete(id)};
const request=async(url,init)=>{
 calls.push({url,init});assert.equal(init.credentials,'omit');assert.equal(init.redirect,'error');assert.equal(init.cache,'no-store');assert.equal(init.referrerPolicy,'no-referrer');
 assert.equal(init.headers.Authorization,'Bearer '+token);
 const user=url==='https://api.github.com/user';assert.ok(user||url==='https://api.github.com/repos/Laubscher/Anelloviruses');
 const status=user?userStatus:repoStatus;
 return {ok:status===200,status,json:async()=>user?{login}:{full_name:fullName,permissions:{push}}};
};
const options={window:win,fetch:request};
"""


def test_connect_checks_access_and_stores_only_token_in_tab_session():
    assert run_node(PRELUDE + r"""
(async()=>{
 const session=createGitHubSession(options);let updates=0;session.subscribe(()=>{throw new Error('unmounted observer')});session.subscribe(()=>updates++);
 assert.equal(await session.connect(' '+token+' '),'curator');
 assert.equal(session.account(),'curator');assert.equal(session.credential(),token);assert.equal(session.remembered(),true);
 assert.deepEqual(JSON.parse(entries.get(key)),{token});assert.equal(entries.size,1);
 assert.equal(calls.length,2);assert.ok(calls.every(c=>!c.url.includes(token)&&!c.init.body));
 assert.equal(timers.size,0);assert.ok(updates>=2);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_reload_and_genus_navigation_revalidate_saved_token_without_reentry():
    assert run_node(PRELUDE + r"""
(async()=>{
 const first=createGitHubSession(options);await first.connect(token);first.suspend();
 assert.equal(first.credential(),'');assert.equal(first.account(),'');assert.ok(entries.has(key));
 const reloaded=createGitHubSession(options);assert.equal(reloaded.account(),'');await reloaded.restore();
 assert.equal(reloaded.account(),'curator');assert.equal(calls.length,4);
 reloaded.suspend();win.location.pathname='/Anelloviruses/candidates/betatorquevirus-A.html';
 const next=createGitHubSession(options);await next.restore();assert.equal(next.account(),'curator');assert.equal(calls.length,6);
 next.disconnect();assert.equal(next.credential(),'');assert.equal(entries.size,0);
 const after=createGitHubSession(options);assert.equal(await after.restore(),'');assert.equal(calls.length,6);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


@pytest.mark.parametrize("failure", ["expired", "forbidden", "not_writer", "wrong_repo", "invalid_login"])
def test_saved_invalid_or_unauthorized_tokens_are_cleared(failure):
    assert run_node(PRELUDE + "\nconst failure=" + json.dumps(failure) + ";\n" + r"""
(async()=>{
 entries.set(key,JSON.stringify({token}));
 if(failure==='expired')userStatus=401;
 if(failure==='forbidden')repoStatus=403;
 if(failure==='not_writer')push=false;
 if(failure==='wrong_repo')fullName='Elsewhere/Repository';
 if(failure==='invalid_login')login='<script>';
 const session=createGitHubSession(options);
 await assert.rejects(session.restore(),error=>!error.message.includes(token));
 assert.equal(session.credential(),'');assert.equal(session.account(),'');assert.equal(session.remembered(),false);assert.equal(entries.size,0);assert.equal(timers.size,0);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


@pytest.mark.parametrize("failure", ["getter", "read", "write"])
def test_storage_failures_fall_back_to_verified_memory_only(failure):
    assert run_node(PRELUDE + "\nconst failure=" + json.dumps(failure) + ";\n" + r"""
(async()=>{
 if(failure==='getter')Object.defineProperty(win,'sessionStorage',{get(){throw new Error('blocked')}});
 if(failure==='read')storage.getItem=()=>{throw new Error('blocked')};
 if(failure==='write')storage.setItem=()=>{throw new Error('quota')};
 const session=createGitHubSession(options);assert.equal(await session.restore(),'');
 assert.equal(await session.connect(token),'curator');assert.equal(session.account(),'curator');assert.equal(session.credential(),token);
 assert.equal(session.remembered(),false);assert.equal(session.storageAvailable(),false);assert.equal(entries.size,0);
 session.suspend();assert.equal(session.credential(),'');assert.equal(timers.size,0);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


@pytest.mark.parametrize("action", ["disconnect", "suspend"])
def test_cancelled_restore_cannot_reenable_editing(action):
    assert run_node(PRELUDE + "\nconst action=" + json.dumps(action) + ";\n" + r"""
(async()=>{
 entries.set(key,JSON.stringify({token}));let resolve;
 const waiting=new Promise(done=>resolve=done);
 const session=createGitHubSession({...options,fetch:async(...args)=>{await waiting;return request(...args)}});
 const attempt=session.restore();session[action]();resolve();await assert.rejects(attempt,/cancelled/);
 assert.equal(session.credential(),'');assert.equal(session.account(),'');assert.equal(entries.has(key),action==='suspend');assert.equal(timers.size,0);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_new_connect_cannot_restore_older_inflight_credentials():
    assert run_node(PRELUDE + r"""
(async()=>{
 let resolve;const wait=new Promise(done=>resolve=done);let delayed=true;
 const session=createGitHubSession({...options,fetch:async(...args)=>{if(delayed)await wait;return request(...args)}});
 const first=session.connect(token);first.catch(()=>{});delayed=false;
 const second=session.connect(token);assert.equal(await second,'curator');resolve();await assert.rejects(first,/cancelled/);
 assert.equal(session.account(),'curator');assert.equal(JSON.parse(entries.get(key)).token,token);assert.equal(timers.size,0);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_corrupt_saved_values_and_bad_input_never_reach_github():
    assert run_node(PRELUDE + r"""
(async()=>{
 const session=createGitHubSession(options);
 for(const raw of ['not JSON','null','{"token":42}',JSON.stringify({token:'not-a-token'}),'x'.repeat(1025)]){
  entries.set(key,raw);assert.equal(await session.restore(),'');assert.equal(entries.size,0);
 }
 for(const value of [null,'bad','github_pat_\n'+'x'.repeat(40),'https://example.com'])await assert.rejects(session.connect(value),/personal access token/);
 assert.equal(calls.length,0);assert.equal(session.credential(),'');
 win.location.origin='https://attacker.example';assert.throws(()=>createGitHubSession(options),/Candidates/);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_network_and_json_errors_never_echo_credentials():
    assert run_node(PRELUDE + r"""
(async()=>{
 for(const fetch of [async()=>{throw new Error(token)},async()=>({ok:true,status:200,json:async()=>{throw new SyntaxError(token)}})]){
  const session=createGitHubSession({...options,fetch});await assert.rejects(session.connect(token),error=>!error.message.includes(token));
  assert.equal(session.account(),'');assert.equal(entries.size,0);assert.equal(timers.size,0);
 }
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_shared_session_enables_all_clients_and_revokes_inflight_write():
    assert run_node(ANNOTATION_PRELUDE + r"""
(async()=>{
 let credential=token,account='curator';const listeners=[];
 const auth={credential:()=>credential,account:()=>account,subscribe(fn){listeners.push(fn)},disconnect(){credential='';account='';listeners.forEach(fn=>fn())}};
 const client=createCandidateAnnotationClient(context,{fetch,crypto,auth});
 const other=createCandidateAnnotationClient(context,{fetch,crypto,auth});
 assert.equal(client.account(),'curator');assert.equal(other.account(),'curator');
 await client.submit([{representative:'AC1',value:'A1'}]);
 assert.ok(calls.every(c=>c.init.headers.Authorization==='Bearer '+token));
 client.disconnect();assert.equal(other.account(),'');await assert.rejects(other.submit([{representative:'AC1',value:'A2'}]));
 existing=null;credential=token;account='curator';listeners.forEach(fn=>fn());
 const delayed=async(url,init)=>{const value=await fetch(url,init);if(url.includes('/state.json'))auth.disconnect();return value};
 const inflight=createCandidateAnnotationClient(context,{fetch:delayed,crypto,auth});
 const before=calls.filter(c=>c.init.method==='PUT').length;
 await assert.rejects(inflight.submit([{representative:'AC1',value:'A1'}]),/disconnected|Connect/);
 assert.equal(calls.filter(c=>c.init.method==='PUT').length,before);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""", annotation=True)["passed"]


def test_session_storage_is_central_and_navigation_preserves_saved_connection():
    source = (HERE / "github_auth.js").read_text()
    assert "sessionStorage" in source and "localStorage" not in source
    assert "pageshow" in source and "event.persisted" in source
    assert "input.value='';session.suspend()" in source
    assert "const value=input.value;input.value=''" in source
    assert 'id="githubToken" type="password"' in source
    for name in ["annotation_client.js", "curation_client.js"]:
        text = (HERE / name).read_text()
        assert "options.auth.suspend()" in text
        assert "sessionStorage" not in text and "localStorage" not in text
    assert "curationToken" not in (HERE / "curation.html").read_text()
    assert "annotationToken" not in (HERE / "annotation_client.js").read_text()
    assert not (HERE / "github_callback.html").exists()


def test_invalid_replacement_and_changed_saved_state_clear_existing_identity():
    assert run_node(PRELUDE + r"""
(async()=>{
 const session=createGitHubSession(options);await session.connect(token);
 await assert.rejects(session.connect('invalid'),/personal access token/);assert.equal(session.credential(),'');assert.equal(entries.size,0);
 await session.connect(token);entries.set(key,'invalid JSON');assert.equal(await session.restore(),'');assert.equal(session.account(),'');assert.equal(entries.size,0);
 await session.connect(token);entries.clear();assert.equal(await session.restore(),'');assert.equal(session.credential(),'');assert.equal(session.remembered(),false);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_disconnect_reports_storage_erasure_failure_without_retaining_memory():
    assert run_node(PRELUDE + r"""
(async()=>{
 const session=createGitHubSession(options);await session.connect(token);
 storage.removeItem=()=>{throw new Error('blocked')};
 assert.equal(session.disconnect(),false);assert.equal(session.credential(),'');assert.equal(session.account(),'');assert.equal(session.storageAvailable(),false);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_same_tab_editor_login_logout_and_unmount_are_scoped_to_the_shared_session():
    assert run_node(PRELUDE + r"""
(async()=>{
 const listeners={},nodes={},el=id=>nodes[id]??={value:'',textContent:''};
 Object.assign(globalThis,{
  sessionStorage:storage, location:win.location, fetch:request, addEventListener(k,fn){listeners[k]=fn},
  document:{createElement:()=>({setAttribute(){},addEventListener(){}}),body:{append(){}}}
 });
 const tick=()=>new Promise(resolve=>setImmediate(resolve));
 const outer=mountGitHubAuth({el,publicPage:true}),editor=createGitHubSession(options);
 await tick();
 await editor.connect(token);
 const event={storageArea:storage,key,newValue:entries.get(key)};
 for(const other of [{...event,key:'other'}, {...event,storageArea:{}}, {...event,newValue:null}]){
  listeners.storage(other);
 }
 await tick();
 assert.equal(calls.length,2);assert.equal(outer.account(),'');
 listeners.storage(event);await tick();
 assert.equal(calls.length,4);assert.equal(outer.account(),'curator');
 editor.suspend();
 assert.ok(entries.has(key));assert.equal(outer.account(),'curator');
 await editor.restore();editor.disconnect();
 listeners.storage({...event,newValue:null});
 assert.equal(outer.credential(),'');assert.equal(outer.account(),'');
 await tick();
 assert.equal(calls.length,6);assert.equal(entries.size,0);
 listeners.pagehide();
 await editor.connect(token);
 listeners.storage(event);await tick();
 assert.equal(outer.credential(),'');assert.equal(calls.length,8);
 listeners.pageshow({persisted:true});await tick();
 assert.equal(outer.account(),'curator');assert.equal(calls.length,10);
 storage.removeItem(key);listeners.storage({storageArea:storage,key:null,newValue:null});
 assert.equal(outer.credential(),'');
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]


def test_slow_restore_never_recreates_or_deletes_another_frames_login():
    assert run_node(PRELUDE + r"""
(async()=>{
 for(const value of [null,JSON.stringify({token:'ghp_'+'y'.repeat(42)})]){
  let finish;const wait=new Promise(resolve=>finish=resolve);
  entries.set(key,JSON.stringify({token}));
  const session=createGitHubSession({...options,fetch:async(...args)=>{await wait;return request(...args)}});
  const pending=session.restore();
  if(value===null)storage.removeItem(key);else storage.setItem(key,value);
  finish();
  await assert.rejects(pending,/changed/);
  assert.equal(storage.getItem(key),value);assert.equal(session.account(),'');assert.equal(session.credential(),'');
 }
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
