"""Changing the selected topology must switch the tree, comparisons and downloads together."""

import json

import pytest

from test_candidate_ui import candidate
from test_group_ui import HERE, run_js


@pytest.mark.parametrize("mode,engine", [
    ("offline", "IQ-TREE"), ("web", "IQ-TREE"), ("whole", "IQ-TREE"), ("public", "IQ-TREE"),
    ("offline", "FastTree"), ("web", "FastTree"), ("whole", "FastTree"),
])
def test_candidate_topology_switch(candidate, mode, engine):
    candidate.update(iqtree={"version": "2.3", "models": {"nt": "GTR+F+G4", "aa": "LG+F+G4"},
                             "sh_alrt": 1000, "ufboot": 1000},
                     annotation_context={"generation": 5}, curation_context={"generation": 5})
    if engine == "FastTree":
        candidate["iqtree"] = {"engine": engine, "version": "2.1.11", "models": {"nt": "GTR+CAT", "aa": "LG+CAT"}}
    if mode == "whole":
        candidate["preview"]["whole_tree"] = True
    if mode == "public":
        for key in ("preview", "annotation_context", "curation_context", "fasttree"):
            candidate.pop(key)
    client = (HERE / "client.js").read_text().removesuffix("route();\n")
    result = run_js(
        "const record=" + json.dumps(candidate) + ",scenario=" + json.dumps(mode) + ";\n" + r"""
const assert=require('node:assert/strict'),{gzipSync}=require('node:zlib');
const {webcrypto,createHash}=require('node:crypto');
if(!globalThis.crypto)globalThis.crypto=webcrypto;
const engine=record.iqtree.engine||'IQ-TREE';
const section=scenario==='public'?'phylogeny':'candidates';
const location=new URL('https://example.test/'+section+'/example.html?molecule=aa');
const files=new Map(),elements=new Map(),saved=[];
const document={documentElement:{outerHTML:''},querySelectorAll:()=>[],
 createElement:()=>({get innerHTML(){return this.textContent}}),
 getElementById(id){
  if(!elements.has(id))elements.set(id,{hidden:true,
   addEventListener(key,cb){this[key]=cb},setAttribute(k,v){this[k]=v},
   replaceChildren(){},add(){}});
  return elements.get(id);
 }};
function Option(){}
function addEventListener(){}
const window={history:{replaceState(_s,_t,href){location.href=href}}};
function table(kind){
 if(scenario==='whole')return null;
 const payload={nodes:{inner:[kind]},root:kind};
 const encoded=gzipSync(JSON.stringify(payload));
 if(scenario==='offline')return encoded.toString('base64');
 const sha256=createHash('sha256').update(encoded).digest('hex');
 const url='data/example/changes-'+(kind==='aa'?'aa-':'')+'0.bin?v='+sha256.slice(0,16);
 files.set(new URL(url,location.href).href,encoded);
 return {summary:{inner:[0,1,2,3,4]},root:kind,parts:[{url,sha256}]};
}
async function fetch(url){assert(files.has(url.href));return new Response(files.get(url.href))}
const source={mode:scenario==='public'?'tree':'preview',sets:{example:record},initial:'example'};
const alternate={tree:structuredClone(record.json.tree),description:'Protein tree',newick:'((AC1,AC3),AC2);',comparison:table('aa')};
const tips=alternate.tree.children;
[tips[0].children[1],tips[1]]=[tips[1],tips[0].children[1]];
for(const [id,data] of Object.entries({payload:source,'comparison-data':{example:table('nt')},'iq-aa':alternate})){
 document.getElementById(id).textContent=JSON.stringify(data);
}
window.SCAN_READER=gzipSync('<script id="auspice-dataset">{}</script><script id="scan-navigation">{}</script><script id="scan-comparisons">{}</script>').toString('base64');
""" + client + r"""
function embedded(key){return JSON.parse(reader.srcdoc.split('id="'+key+'">')[1].split('<')[0])}
(async()=>{
 save=(filename,body)=>saved.push([filename,body]);
 await display('example',{group:'A',species:'homin1'});
 for(const kind of ['aa','nt','aa']){
  const aa=kind==='aa',other=aa?'nt':'aa';
  assert.equal(el('moleculeNavigation').hidden,false);
  assert.equal(el('tree'+kind.toUpperCase())['aria-pressed'],'true');
  assert.equal(new URL(el('otherTree').href).searchParams.get('molecule'),other);
  assert.equal(location.searchParams.get('molecule'),kind);
  assert.equal(view.annotation_context,sets.example.annotation_context);
  assert.equal(view.curation_context,sets.example.curation_context);
  assert(document.title.includes(engine+' '+kind.toUpperCase()));
  const methods=el('genusMethods').innerHTML;
  if(engine==='FastTree'){
   assert.match(methods,/FastTree 2\.1\.11.*GTR\+CAT.*LG\+CAT.*SH-like local support/);
   assert.doesNotMatch(methods,/IQ-TREE|UFBoot|SH-aLRT|NaN/);
  }else{
   assert.match(methods,/IQ-TREE 2\.3/);
   assert.doesNotMatch(methods,/FastTree/);
  }
  const data=embedded('auspice-dataset'),nav=embedded('scan-navigation'),table=embedded('scan-comparisons');
  assert.equal(data.tree.children[1].name,aa?'AC2':'AC3');
  assert.equal(data.meta.scanellome.molecule,kind);
  assert.match(nav.query,/f_group=A&f_species=homin1/);
  if(scenario==='whole')assert.deepEqual(table,{});
  else assert.equal(table.root,kind);
  if(scenario==='public'){
   assert.match(el('genusMethods').innerHTML,/Complete genus tree/);
   assert.match(el('mt').textContent,new RegExp('IQ-TREE '+kind.toUpperCase()));
   assert.equal(el('picker').hidden,false);
   assert.equal(el('detailInfo').hidden,false);
  }
  if(['web','public'].includes(scenario))assert.deepEqual((await window.scanLoadChanges(serial,'inner')).row,[kind]);
  if(scenario==='offline')assert.deepEqual(table.nodes.inner,[kind]);
  reader.contentWindow={SCAN_NAME:current,scanHover:()=>null};
  reader.contentDocument={addEventListener(){},getElementById(){return {textContent:JSON.stringify(nav)}}};
  reader.load();
  const react={createElement:(_tag,_props,...children)=>children};
  const hover=attrs=>reader.contentWindow.scanHover(react,{node_attrs:attrs});
  assert.equal(hover({}),null);
  if(engine==='FastTree'){
   assert.equal(hover({sh_like:{value:0}})[0][0],'SH-like local support 0');
   assert.equal(hover({sh_like:{value:0.983}})[0][0],'SH-like local support 0.983');
  }else assert.match(hover({sh_alrt:{value:0},ufboot:{value:93}})[0][0],/SH-aLRT 0% - UFBoot 93%/);
  el('nwk').onclick();el('json').onclick();
  const [nwk,json]=saved.splice(0);
  assert(nwk[0].endsWith('-'+engine+'-'+kind.toUpperCase()+'.nwk'));
  assert.equal(nwk[1],aa?alternate.newick:record.newick);
  assert(json[0].endsWith('-'+engine+'-'+kind.toUpperCase()+'.json'));
  assert.deepEqual(JSON.parse(json[1]).tree,data.tree);
  const old=serial;
  await el('tree'+other.toUpperCase()).onclick();
  reader.load(); // A late load event from the previous topology cannot unlock the controls.
  assert.equal(el('nwk').disabled,true);
  await assert.rejects(window.scanLoadChanges(old,'inner'));
 }
 assert.deepEqual(sets.example,record);
 console.log(JSON.stringify(true));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result is True


def test_public_page_keeps_two_verified_topologies_and_independent_assets(tmp_path, monkeypatch):
    from scanellome_db.visualization import dual_trees, render_pages, tree_assets
    from test_candidate_ui import embedded
    from test_iq_whole_pair import GENUS, prepared

    folder = tmp_path / GENUS
    folder.mkdir()
    _, stats, report, date = prepared(folder)
    stats["review"] = dict(database_files=4, released_representatives=1,
                           omitted_files=0, omitted_representatives=[], exclusions=[])
    manifest = folder / "iq.json"
    manifest.write_text(json.dumps(dict(json.loads(manifest.read_bytes()), translation="public")))
    record = dual_trees.public_record(folder, stats, report["version"], "c" * 40, date)
    # Public builds load a serialized record before publishing.
    record = json.loads(json.dumps(record))
    key = GENUS.lower()
    page = tmp_path / "phylogeny" / f"{key}.html"
    files = {}
    doc = render_pages.render(tmp_path, "tree", {key: record}, key, assets=files)
    payload = embedded(doc, "payload")
    assert payload["mode"] == "tree" and "preview" not in payload["sets"][key]
    assert "The Newick preserves the selected IQ-TREE topology" in doc
    assert "The Newick preserves the original FastTree" not in doc
    assert 'id="previewNotice"' not in doc and 'id="githubAuth"' not in doc
    assert "AA (LG+F+G4)" in embedded(doc, "iq-aa")["description"]
    assert embedded(doc, "iq-aa")["newick"] == record["aa_newick"]
    assert all(path.startswith("phylogeny/") for path in files)
    for asset in ("aa", "codons", "changes-0", "changes-aa-0"):
        assert f"phylogeny/data/{key}/{asset}.bin" in files
    for path, data in files.items():
        path = tmp_path / path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data)
    restored = tree_assets.restore_alignments(page, payload["sets"][key])
    assert restored == record
    nt = tree_assets.cached_comparison(page, doc, key, web=True)
    aa = tree_assets.cached_protein_comparison(page, doc, record["aa_newick"], web=True)
    assert nt["parts"] != aa["parts"]
    assert tree_assets.cached_protein_comparison(page, doc, record["newick"], web=True) is None
    monkeypatch.setattr(render_pages, "comparisons", lambda _: pytest.fail("Unexpected recomputation"))
    assert render_pages.render(tmp_path, "tree", {key: restored}, key, assets={},
                               cached_comparison=nt, cached_aa=aa) == doc
    (tmp_path / f"phylogeny/data/{key}/changes-aa-0.bin").write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="Invalid tree asset"):
        tree_assets.cached_protein_comparison(page, doc, record["aa_newick"], web=True)


def test_versioned_representative_download_matches_current_candidate(candidate):
    from scanellome_db.visualization.render_pages import render_preview

    candidate["candidate_publication"] = dict(generation=3, tree_generation=3, status="current",
                                                representatives=3, open_review=0)
    link = 'href="alphatorquevirus/representatives.fasta"'
    assert f'download="Alphatorquevirus_2026.1.rc1.fasta" {link}' in render_preview(candidate, public=True)
    candidate["candidate_publication"].update(status="previous", target_version="2026.2")
    assert f'download="Alphatorquevirus_2026.2.fasta" {link}' in render_preview(candidate, public=True)
    candidate["candidate_publication"]["target_version"] = '2026.1" onclick="malformed'
    assert f'<a download {link}' in render_preview(candidate, public=True)


def test_fasttree_preview_labels_both_trees_and_keeps_their_own_support(tmp_path):
    from scanellome_db.candidate_pages import sha256
    from scanellome_db.visualization import dual_trees, render_pages
    from test_candidate_ui import embedded
    from test_iq_whole_pair import prepared

    args = prepared(tmp_path)
    path = tmp_path / "iq.json"
    manifest = json.loads(path.read_bytes())
    for key in ("seed", "sh_alrt", "ufboot"):
        del manifest[key]
    manifest.update(engine="FastTree", version="2.1.11", models=dual_trees.FASTTREE_MODELS)
    for molecule, tree in (("nt", "((A:1,B:1)0.901:0.1,C:1,D:1);"), ("aa", "((A:1,C:1)0.775:0.4,B:1,D:1);")):
        (tmp_path / dual_trees.TREES[molecule]).write_text(tree)
        manifest["tree_sha256"][molecule] = sha256(tree.encode())
    path.write_text(json.dumps(manifest))
    record = dual_trees.candidate_record(*args)
    record["preview"] = dict(input_kind="candidate_sequences", label="Candidate", source_label="snapshot",
                             candidates=4, references=0)
    doc = render_pages.render_preview(record)
    assert 'aria-label="FastTree topology"' in doc and "<strong>FastTree</strong>" in doc
    assert "The Newick preserves the selected FastTree topology" in doc
    assert "The Newick preserves the selected IQ-TREE topology" not in doc
    aa = embedded(doc, "iq-aa")
    assert "FastTree 2.1.11 - AA (LG+CAT)" in aa["description"]
    assert "FastTree 2.1.11 - NT (GTR+CAT)" in record["json"]["meta"]["description"]
    for tree, support in ((record["json"]["tree"], 0.901), (aa["tree"], 0.775)):
        assert any(child["node_attrs"].get("sh_like") == {"value": support} for child in tree["children"])
        assert all(not {"sh_alrt", "ufboot"}.intersection(child["node_attrs"]) for child in tree["children"])
