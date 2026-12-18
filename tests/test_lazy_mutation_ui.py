from pathlib import Path
import shutil
import subprocess

import pytest


@pytest.mark.skipif(not shutil.which("node"), reason="Node.js not installed")
def test_mutation_details_load_on_expansion_only():
    ui = (Path(__file__).parents[1] / "scanellome_db/visualization/ui.html").read_text()
    script = ui[ui.index("function sequenceCalls("):ui.index("window.scanTipLink=")]
    cases = """
import assert from 'node:assert/strict';
const node={name:'tip'},scanNavigation={ticket:9};
const row=[[[3,['A1B']],[0,[]]],[[4,[]],[5,['B2C']]]];
const scanDiffs={summary:{tip:[0,1,null,0,1]},root:'root'};
const state=[],calls=[];
let effect,cursor;
const React={
 createElement:(tag,props,...children)=>({tag,props,children}),
 useState(value){
  const i=cursor++;
  if(!(i in state))state[i]=typeof value==='function'?value():value;
  return [state[i],v=>{state[i]=typeof v==='function'?v(state[i]):v}];
 },
 useEffect(fn){effect=fn}
};
function render(){
 cursor=0;
 return scanMutations({React,node,counts:scanCounts(node.name)}).children[1];
}
window.parent.scanLoadChanges=async (...args)=>{
 calls.push(args);
 if(calls.length===2)throw Error();
 return {row};
};
assert.equal(window.scanHover(React,node).children[0],'Inferred on branch - 1 AA, N/A NT');
assert.equal(window.scanHover(React,{name:'root'}),null);
const section=render();
effect();
assert.equal(calls.length,0);
section.props.onToggle({currentTarget:{open:true}});
render();
const cancel=effect();
cancel();
await Promise.resolve();
assert.match(JSON.stringify(render()),/Loading mutations/);
effect();
await Promise.resolve();
const error=render().children[1].children[0];
assert.match(JSON.stringify(error),/Retry/);
error.children[1].props.onClick();
render();
effect();
await Promise.resolve();
assert.match(JSON.stringify(render()),/A1B/);
effect();
assert.deepEqual(calls,Array(3).fill([9,'tip']));
delete scanDiffs.summary;
scanDiffs.nodes={tip:row,root:[null,null]};
assert.deepEqual(scanCounts('tip'),[1,'N/A',0,1]);
assert.equal(scanCounts('root'),null);
"""
    subprocess.run(["node", "--input-type=module", "-e", "const window={parent:{}};\n" + script + cases], check=True)
