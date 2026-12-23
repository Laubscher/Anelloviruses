"""Taxonomy review is a projection of known candidates. Proposals are inert."""

from copy import deepcopy
import json
from pathlib import Path

import pytest
import yaml

from scanellome_db import candidate_pages, github_auth, publication, taxonomic_review as review
from scanellome_db.candidate_artifacts import annotation_request_path, queued_request_path
from scanellome_db.candidate_state import json_bytes, sha
from test_candidate_pages import GENUS, pages, snapshot_bundle, state_bundle


ID = "24dbc019-a65b-4dad-955f-3227c55ef22a"
DATA = f"candidates/taxonomy/{GENUS.lower()}.json"
REQUEST = f"{review.REQUESTS}/{GENUS}/{ID}.json"


def test_snapshot_preserves_exact_tip_and_restricts_cluster_context(repo):
    bundle = snapshot_bundle()
    original = deepcopy(bundle)
    data = review.snapshot(repo, GENUS, bundle)
    assert bundle == original
    assert data["schema"] == "scanellome-taxonomy-v1" and data["history"] == []
    assert data["state_sha256"] == bundle["state_sha256"] == data["context"]["state_sha256"]
    assert data["generation"] == 1 and data["target_version"] == "2026.1"
    tip = data["tips"]["XY100002"]
    assert tip["sequence_sha256"] == sha(b"ATGCCCTAA")
    assert tip["coding_sha256"] == sha(b"ATGCCC")
    assert tip["group"] == "A" and tip["representative"] == "XY100001"
    assert tip["link"]["status"] == "unmeasured" and tip["link"]["identity_pct"] is None
    assert data["summary"]["unmeasured"] == 2 and data["tips"]["XY100001"]["link"] is None
    cluster = data["context"]["clusters"]["XY100001"]
    assert set(cluster) == {"members", "representative", "cluster_sha256"}
    assert cluster["members"] == ["XY100001", "XY100002"]
    assert not {"hosts", "host_conflicts"} & data["context"].keys()
    assert "ATGCCCTAA" not in json.dumps(data)


@pytest.mark.parametrize("name", ["state.json", "all_sequences.fasta", "members.json"])
def test_changed_candidate_bytes_cannot_be_used(repo, name):
    bundle = snapshot_bundle()
    bundle["files"][name] += b" "
    with pytest.raises(ValueError):
        review.snapshot(repo, GENUS, bundle)


def test_stale_member_is_read_only_with_no_identity_attributed(repo):
    bundle = snapshot_bundle()
    state, files = bundle["state"], bundle["files"]
    members = json.loads(files["members.json"])
    members["XY100002"]["sequence_sha256"] = "0" * 64
    files["members.json"] = json_bytes(members)
    state["members_sha256"] = sha(files["members.json"])
    files["state.json"] = json_bytes(state)
    bundle["state_sha256"] = sha(files["state.json"])
    data = review.snapshot(repo, GENUS, bundle)
    assert data["context"] is None
    tip = data["tips"]["XY100002"]
    assert tip["link"] is tip["representative"] is None


def proposal():
    edit = dict(accession="XY100002", sequence_sha256=sha(b"ATGCCCTAA"),
                from_species=GENUS + "_homin1", species=GENUS + "_homin2",
                from_genotype="n/a", genotype="X-1", view="nt", note="Check split on both trees.")
    return dict(schema=review.SCHEMA, request_id=ID, genus=GENUS, state_sha256="c" * 64,
                release="2025.3", revision="d" * 40, trees={"nt": "e" * 64, "aa": "f" * 64},
                edits=[edit])


def save(repo, value):
    path = repo.root / REQUEST
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(json_bytes(value))
    return path


def test_history_is_typed_and_does_not_apply_even_a_valid_edit(repo):
    item = proposal()
    item["extra"] = "discard me"
    item["edits"][0]["extra"] = "discard me"
    save(repo, item)
    bundle = snapshot_bundle()
    original = deepcopy(bundle)
    data = review.snapshot(repo, GENUS, bundle)
    entry, = data["history"]
    assert entry["edits"] == proposal()["edits"] and "extra" not in entry
    assert entry["state_sha256"] != data["state_sha256"]
    assert data["tips"]["XY100002"]["genotype"] == "n/a"
    assert data["tips"]["XY100002"]["species"] == GENUS + "_homin1"
    assert original == bundle


@pytest.mark.parametrize("change", [
    {"schema": "old"}, {"request_id": "a" * 32}, {"genus": "Betatorquevirus"},
    {"state_sha256": "123"}, {"release": "../tmp"}, {"revision": "main"},
    {"trees": {"nt": "e" * 64}}, {"edits": []}, {"edits": proposal()["edits"] * 2},
    *[{"edits": [proposal()["edits"][0] | patch]} for patch in (
        {"accession": "../outside"}, {"sequence_sha256": "xyz"}, {"view": "consensus"},
        {"note": " "}, {"note": "A" * 501}, {"genotype": "invalid value"}, {"species": "<script>"},
    )],
])
def test_invalid_proposal_is_skipped(repo, change):
    save(repo, proposal() | change)
    assert not list(review._proposals(repo, GENUS))


def test_skip_linked_or_oversized_proposals(repo, tmp_path):
    path = save(repo, proposal())
    external = path.rename(tmp_path / "external")
    path.symlink_to(external)
    assert not list(review._proposals(repo, GENUS))
    path.unlink()
    path.write_bytes(external.read_bytes() + b" " * (1024 * 1024))
    assert not list(review._proposals(repo, GENUS))
    path.unlink()
    path.parent.rmdir()
    path.parent.symlink_to(tmp_path)
    with pytest.raises(ValueError):
        list(review._proposals(repo, GENUS))


def test_offline_render_escapes_script_end_and_omits_auth(tmp_path, monkeypatch):
    monkeypatch.setattr(review, "ROOT", tmp_path)
    (tmp_path / "taxonomy.html").write_text("@@CONNECT@@\n@@DATA@@\n@@SCRIPT@@")
    (tmp_path / "github_auth.js").write_text("auth()")
    (tmp_path / "annotation_client.js").write_text("submit()")
    (tmp_path / "taxonomy.js").write_text("show()")
    value = {"note": "</script><script>bad()</script>"}
    offline = review.render(preview=value).decode().splitlines()
    assert offline[0] == "'none'" and offline[2:] == ["show()"]
    assert "<" not in offline[1] and json.loads(offline[1])["preview"] == value
    online = review.render().decode().splitlines()
    assert "https://api.github.com" in online[0] and online[2:] == ["auth()", "submit()", "show()"]


def test_attach_is_idempotent_and_skips_absent_legacy_or_stale_inputs(repo, tmp_path, monkeypatch):
    monkeypatch.setattr(review, "render", lambda: b"taxonomy page")
    bundle = snapshot_bundle()
    files = {}
    review.attach(tmp_path, files, repo, states={GENUS: bundle})
    assert not files
    files[review.INDEX] = b"<h1>Candidates</h1>"
    for old in (None, state_bundle(), bundle):
        review.attach(tmp_path, files, repo, states={GENUS: old}, current_states={GENUS: b"newer"})
    assert DATA not in files
    for _ in range(2):
        review.attach(tmp_path, files, repo, states={GENUS: bundle})
    assert set(files) == {review.INDEX, review.PAGE, DATA}
    assert files[review.INDEX].count(b'href="taxonomy.html"') == 1
    assert json.loads(files[DATA])["state_sha256"] == bundle["state_sha256"]
    index = tmp_path / review.INDEX
    index.parent.mkdir()
    index.symlink_to(repo.src / "acc.csv")
    with pytest.raises(ValueError):
        review.attach(tmp_path, {}, repo, states={})


def test_taxonomy_proposals_only_trigger_interface_refresh():
    workflow = Path(__file__).parents[1] / ".github/workflows/candidate-site.yml"
    doc = yaml.load(workflow.read_text(), Loader=yaml.BaseLoader)
    assert doc["on"]["push"]["branches"] == ["dev"]
    assert review.REQUESTS + "/*/*.json" in doc["on"]["push"]["paths"]
    assert queued_request_path(REQUEST) and not annotation_request_path(REQUEST)
    assert not queued_request_path(REQUEST.replace(ID, "invalid"))
    assert not queued_request_path(REQUEST.replace(GENUS, "Unclassified"))


def test_publishing_candidates_and_refreshing_interface_both_include_taxonomy(repo, pages, monkeypatch):
    bundle = snapshot_bundle()
    files, state = bundle["files"], bundle["state"]
    files["review.json"] = json_bytes(dict(schema="scanellome-candidate-review-v1", genus=GENUS, records={}))
    state["review_sha256"] = sha(files["review.json"])
    state["counts"]["eligible_sequences"] = 4
    files["state.json"] = json_bytes(state)
    local = repo.root / "candidates" / GENUS
    local.mkdir(parents=True)
    for name, content in files.items():
        (local / name).write_bytes(content)

    class Service:
        def git(self, *args):
            return b""

        def blob(self, ref, name):
            path = repo.root / name
            return path.read_bytes() if path.is_file() else None

        def commit_pages(self, api, planner, message, before_push):
            result = planner(pages)
            before_push(pages)
            return result

    for module in (publication, candidate_pages):
        monkeypatch.setattr(module, "Publisher", lambda repo: Service())
    planned = candidate_pages.publish_candidates(repo.root, repo.root / "bundle", "a" * 40,
                                                 object(), genera=[GENUS], dry_run=False)
    assert review.PAGE in planned and DATA in planned
    assert b'href="taxonomy.html"' in planned[review.INDEX]
    assert json.loads(planned[DATA])["history"] == []
    index = pages / review.INDEX
    index.parent.mkdir()
    index.write_bytes(planned[review.INDEX])
    save(repo, proposal())
    refreshed = github_auth.publish_pages(repo.root, token="dummy")
    assert refreshed[review.INDEX].count(b'href="taxonomy.html"') == 1
    assert json.loads(refreshed[DATA])["history"][0]["request_id"] == ID
    assert (pages / "phylogeny/alphatorquevirus.html").read_bytes() == b"published-tree"
    assert all(name.startswith("candidates/") for name in refreshed)


def test_proposal_history_tracks_current_dev_when_tree_checkout_is_older(repo):
    class Service:
        def git(self, *args):
            if args == ("rev-parse", "origin/dev"):
                return b"a" * 40
            assert args == ("ls-tree", "-lz", "a" * 40, "--", f"{review.REQUESTS}/{GENUS}/")
            return b"100644 blob " + b"b" * 40 + b" 700\t" + REQUEST.encode() + b"\0"

        def blob(self, ref, name):
            assert ref == "a" * 40 and name == REQUEST
            return json_bytes(proposal())

    assert not (repo.root / REQUEST).exists()
    assert list(review._proposals(repo, GENUS, Service()))[0]["request_id"] == ID


def test_tree_selection_and_proposal_are_bound_to_the_candidate():
    from test_group_ui import HERE, run_js
    assert run_js((HERE / "taxonomy.js").read_text() + r"""
const assert=require('node:assert/strict');
const leaf=name=>({name,node_attrs:{div:1}});
const branch=(...children)=>({children,node_attrs:{div:0.5}});
const a=leaf('A'),b=leaf('B'),c=leaf('C'),d=leaf('D');
const nt=taxonomy.layout(branch(branch(a,b),branch(c,d)));
const aa=taxonomy.layout(branch(branch(b,c),branch(a,d)));
const matched=new Set(['A','B']);
assert.equal(taxonomy.clade(nt,matched).last,1);
assert.equal(taxonomy.clade(aa,matched),null);
assert.throws(()=>taxonomy.layout(branch(a,a)));
const row={species:'Example_s',genotype:'n/a',sequence_sha256:'a'.repeat(64),representative:'A'};
const data={tips:{A:row,B:{...row,link:{status:'ok'}}},context:{clusters:{A:{members:['A','B']}}}};
const change={accession:'A',species:row.species,from_species:row.species,genotype:'1',from_genotype:'n/a',
 view:'aa',sequence_sha256:row.sequence_sha256,note:'Review'};
const edits=new Map([['A',change]]);
assert.throws(()=>taxonomy.batch(data,edits),/entire/);
edits.set('B',{...change,accession:'B'});
assert.equal(taxonomy.batch(data,edits).length,1);
data.tips.B.link.status='unmeasured';
assert.throws(()=>taxonomy.batch(data,edits),/uncertain/);
data.tips.B.link.status='ok';
change.species='Example_t';
assert.throws(()=>taxonomy.batch(data,edits),/manual/);
const pair={matched,record:{iqtree:{tree_sha256:{}},version:'2026.1'}};
assert.equal(taxonomy.proposal(data,pair,edits,'test').edits.length,2);
assert.equal(taxonomy.status(row,change),'Awaiting review');
matched.delete('B');
assert.throws(()=>taxonomy.proposal(data,pair,edits,'test'));
matched.add('B');
row.sequence_sha256='b'.repeat(64);
assert.equal(taxonomy.status(row,change),'Sequence changed');
assert.throws(()=>taxonomy.proposal(data,pair,edits,'test'));
console.log('true');
""")


def test_proposal_commit_is_separate_and_stale_state_is_rejected():
    from test_group_ui import HERE, run_js
    assert run_js((HERE / "annotation_client.js").read_text() + "\nconst value=" + json.dumps(proposal()) + r""";
const assert=require('node:assert/strict'),crypto=require('node:crypto').webcrypto;
const raw=Buffer.from('{"generation":0}');
const digest=require('node:crypto').createHash('sha256').update(raw).digest('hex');
let writes=0,stale=true,prior;
const api=async(url,opt)=>{
 if(url.endsWith('state.json?ref=dev'))return {ok:true,json:async()=>({type:'file',sha:'a'.repeat(40),
 encoding:'base64',size:raw.length,content:(stale?Buffer.from('{}'):raw).toString('base64')})};
 assert.ok(url.includes('/.github/requests/taxonomy/'+value.genus+'/'+value.request_id+'.json'));
 if(opt.method!=='PUT')return prior?{ok:true,json:async()=>prior}:{ok:false,status:404};
 const payload=JSON.parse(opt.body);
 assert.equal(payload.branch,'dev');
 assert.deepEqual(JSON.parse(Buffer.from(payload.content,'base64')),value);
 prior={type:'file',encoding:'base64',sha:'b'.repeat(40),size:500,content:payload.content};
 writes++;
 return {ok:true,json:async()=>({commit:{sha:'c'.repeat(40)}})};
};
value.state_sha256=digest;
const context={schema:'scanellome-candidate-annotation-context-v1',state_sha256:digest,genus:value.genus,
 request_path:'.github/requests/candidate-annotations/'+value.genus+'.json',clusters:{},receipts:{}};
const client=createCandidateAnnotationClient(context,{fetch:api,auth:{credential:()=> 'fixture',account:()=> 'test',subscribe:fn=>fn()},crypto});
(async()=>{
 await assert.rejects(client.submitTaxonomy(value),/changed/);
 assert.equal(writes,0);stale=false;
 await client.submitTaxonomy(value);
 assert.equal((await client.submitTaxonomy(value)).recovered,true);
 assert.equal(writes,1);
 await assert.rejects(client.submitTaxonomy({...value,request_id:'../../'}));
 console.log('true');
})().catch(err=>{console.error(err);process.exitCode=1});
""")


def test_online_and_offline_taxonomy_share_candidate_branding_and_menu():
    from base64 import b64encode
    from hashlib import sha256
    import re

    styles, header = candidate_pages._site_header()
    logo = "data:image/png;base64," + b64encode((review.ROOT / "blue.png").read_bytes()).decode()
    for offline in [False, True]:
        document = review.render(preview={"Hetorquevirus": {}} if offline else None).decode()
        assert styles in document and document.count('<div class="brand">') == 1
        assert header.split('<div class="external">')[1] in document
        assert 'popovertarget="siteLinks"' in document and 'id="siteLinks" popover="auto"' in document
        src = logo if offline else "../blue.png"
        assert f'<img alt="" src="{src}">' in document
        assert f'<link rel="icon" type="image/png" href="{src}">' in document
        images = "data:" if offline else "'self' data:"
        assert f"img-src {images};" in document
        assert ('id="githubSignIn"' in document) is not offline
        assert ('href="https://laubscher.github.io/Anelloviruses/candidates/index.html"' in document) is offline
        assert ('href="index.html"' in document) is not offline
        script = re.search(r"<script>(.*?)</script>", document, re.S)[1]
        digest = b64encode(sha256(script.encode()).digest()).decode()
        assert f"script-src 'sha256-{digest}'" in document


def test_taxonomy_embeds_the_packaged_auspice_with_hashed_child_scripts():
    from base64 import b64decode, b64encode
    import gzip
    from hashlib import sha256
    import re

    for preview in (None, {"Hetorquevirus": {}}):
        document = review.render(preview=preview).decode()
        encoded = json.loads(re.search(r'id="config">(.*?)</script>', document, re.S)[1])["reader"]
        assert f'window.SCAN_READER="{encoded}"' in (review.ROOT / "reader.js").read_text()
        reader = gzip.decompress(b64decode(encoded)).decode()
        assert 'id="auspice-dataset">' in reader and 'id="scan-comparisons">' in reader
        assert '<canvas id="tree"' not in document and 'frame.srcdoc=' in document
        assert 'id="pick"' in document and 'id="explore"' in document
        policy = re.search(r'script-src ([^;]+);', document)[1].split()
        scripts = re.findall(r"<script>(.*?)</script>", reader + document, re.S)
        hashes = {b64encode(sha256(body.encode()).digest()).decode() for body in scripts}
        assert set(policy) == {f"'sha256-{digest}'" for digest in hashes}
        if preview is not None:
            assert "connect-src 'none'" in document and "function mountGitHubAuth(" not in document


def test_auspice_selection_uses_each_original_topology_and_keeps_public_data_intact():
    from test_group_ui import HERE, run_js
    assert run_js((HERE / "taxonomy.js").read_text() + r"""
const assert=require('node:assert/strict');
const leaf=name=>({name,node_attrs:{div:1,species:{value:'Example_homini1'},ictv:{value:'True'}}});
const split=(name,...children)=>({name,children,node_attrs:{div:0.5}});
const nt=split('ROOT',split('NODE_1',leaf('A'),leaf('B')),leaf('C'));
const aa=split('ROOT',leaf('A'),split('NODE_1',leaf('C'),leaf('B')));
assert.deepEqual(taxonomy.descendants(taxonomy.layout(nt),'NODE_1'),['A','B']);
assert.deepEqual(taxonomy.descendants(taxonomy.layout(aa),'NODE_1'),['C','B']);
assert.deepEqual(taxonomy.descendants(taxonomy.layout(aa),'C'),['C']);
assert.deepEqual(taxonomy.descendants(taxonomy.layout(aa),'stale'),[]);
assert.throws(()=>taxonomy.layout(split('ROOT',split('ROOT',leaf('A')))));
const meta={title:'Example',scanellome:{lifecycle:'public'},colorings:[{key:'species',scale:[['Example_homini1','red']]}]};
const pair={record:{name:'Example',json:{tree:nt,meta}},alternate:{tree:aa,description:'Protein'}};
const before=JSON.stringify(pair);
const dataset=taxonomy.dataset(pair,'aa');
assert.equal(dataset.meta.scanellome.molecule,'aa');
assert.equal(dataset.meta.description,'Protein');
assert.equal(dataset.tree.children[0].node_attrs.species.value,'homini1');
assert.equal(dataset.tree.children[0].node_attrs.ictv.value,'Recognized');
assert.equal(dataset.meta.colorings[0].scale[0][0],'homini1');
assert.equal(JSON.stringify(pair),before);
console.log('true');
""")


def test_mutation_parts_are_pinned_to_genus_molecule_and_digest():
    from test_group_ui import HERE, run_js
    assert run_js((HERE / "taxonomy.js").read_text() + r"""
const assert=require('node:assert/strict'),crypto=require('node:crypto').webcrypto;
const raw=require('node:zlib').gzipSync(JSON.stringify({nodes:{ABC:[1,2]}}));
const sha256=require('node:crypto').createHash('sha256').update(raw).digest('hex');
const url='data/example/changes-aa-0.bin?v='+sha256.slice(0,16);
const ref={url,sha256},table={parts:[ref]};
const pair={record:{name:'Example'},comparisons:{aa:table,nt:table},parts:{[url]:raw.toString('base64')}};
(async()=>{
 assert.deepEqual((await taxonomy.mutationPart(pair,'aa',0)).nodes.ABC,[1,2]);
 await assert.rejects(taxonomy.mutationPart(pair,'nt',0));
 await assert.rejects(taxonomy.mutationPart(pair,'aa',1));
 pair.record.name='Different';
 await assert.rejects(taxonomy.mutationPart(pair,'aa',0));
 pair.record.name='Example';
 pair.parts[url]='AA==';
 await assert.rejects(taxonomy.mutationPart(pair,'aa',0),/match/);
 console.log('true');
})().catch(err=>{console.error(err);process.exitCode=1});
""")
