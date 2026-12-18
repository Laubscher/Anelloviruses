"""Browser-side downloads for split tree pages."""

from test_group_ui import HERE, run_js


def test_tree_downloads_are_lazy_and_verified():
    client = (HERE / "client.js").read_text()
    loaders = client[client.index("async function decompress("):client.index("async function unpack(")]
    clicks = client[client.index("for(const k of ['aa','codons'])"):client.index("el('source').onclick")]
    result = run_js(r"""
const assert=require('node:assert/strict'),{gzipSync}=require('node:zlib');
const {webcrypto,createHash}=require('node:crypto');
if(!globalThis.crypto)globalThis.crypto=webcrypto;
const location=new URL('https://example.test/candidates/example-a.html'),window={};
const elements={aa:{},codons:{},alignmentStatus:{}},el=id=>elements[id];
const files=new Map(),requests=[],saved=[];
const filename=()=>'tree',save=(name,body)=>saved.push([name,body]);
function file(label,text){
 const bytes=gzipSync(text),sha256=createHash('sha256').update(bytes).digest('hex');
 const url='data/example-a/'+label+'.bin?v='+sha256.slice(0,16);
 files.set(new URL(url,location.href).href,bytes);
 return {sha256,url};
}
let corrupt=false,serial=1;
async function fetch(url,options){
 assert.equal(options.mode,'same-origin');
 assert.equal(options.credentials,'omit');
 assert.equal(options.redirect,'error');
 assert.ok(files.has(url.href));
 requests.push(url.href);
 return new Response(corrupt?'stale':files.get(url.href));
}
const view={fasta:{aa:file('aa','first'),codons:file('codons','second')}};
const current='example',changes={example:{
 summary:{one:[0,1,2,3,4],two:[0,0,1,2,3]},
 parts:[file('changes-0',JSON.stringify({nodes:{one:[1],two:[2]},gaps:{one:[3]}}))]
}};
""" + loaders + clicks + r"""
(async()=>{
 assert.equal(requests.length,0);
 await assert.rejects(window.scanLoadChanges(0,'one'));
 await assert.rejects(window.scanLoadChanges(1,'missing'));
 const ref=view.fasta.aa;
 for(const url of ['../a.bin','https://untrusted.example/'+ref.url,ref.url.replace('example-a','example-b')]){
  await assert.rejects(treeAsset({...ref,url},'aa'));
 }
 assert.equal(requests.length,0);
 const [one,two]=await Promise.all(['one','two'].map(k=>window.scanLoadChanges(1,k)));
 assert.deepEqual(one,{row:[1],gaps:[3]});
 assert.deepEqual(two,{row:[2],gaps:undefined});
 assert.equal(requests.length,1);
 const pending=window.scanLoadChanges(1,'one');
 serial++;
 await assert.rejects(pending);
 corrupt=true;
 await el('aa').onclick();
 assert.equal(saved.length,0);
 assert.equal(el('aa').disabled,false);
 assert.equal(el('alignmentStatus').hidden,false);
 corrupt=false;
 await el('aa').onclick();
 assert.equal(await saved[0][1].text(),'first');
 assert.equal(el('alignmentStatus').hidden,true);
 assert.equal(await (await readAlignment(view,'aa')).text(),'first');
 assert.equal(requests.length,3);
 await el('codons').onclick();
 assert.equal(await saved[1][1].text(),'second');
 assert.equal(requests.length,4);
 const local={fasta:{aa:gzipSync('offline').toString('base64')}};
 assert.equal(await (await readAlignment(local,'aa')).text(),'offline');
 assert.equal(requests.length,4);
 console.log(JSON.stringify(true));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result is True
