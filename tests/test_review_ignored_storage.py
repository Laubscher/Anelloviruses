"""Keep display choices independent from curation records, generations and versions."""

import json
from pathlib import Path

from scanellome_db.candidate_artifacts import annotation_request_path, queued_request_path
from scanellome_db.candidate_pages import render_review
from test_annotation_ui import run_node
from test_review_panel import held
from test_review_removal import quality_repo, GENUS

CLIENT = Path(__file__).parents[1] / "scanellome_db/visualization/review_ignored.js"


def test_review_ignored_namespace_does_not_authorize_curation():
    name = ".github/requests/review-ignored/Betatorquevirus/2026.1.json"
    assert queued_request_path(name) and not annotation_request_path(name)
    for bad in ("Unknown/2026.1", "Betatorquevirus/../2026.1", "Betatorquevirus/2026.01",
                "Betatorquevirus/2026.1/2", "Betatorquevirus/2026.1.py"):
        assert not queued_request_path(".github/requests/review-ignored/" + bad + ".json")


def test_version_scoped_controls_even_without_other_actions():
    raw = json.dumps({"records": {"a": held("AA100001", reasons=["no_complete_orf1"])}}).encode()
    bundle = {"state": {"generation": 9, "target_version": "2026.1"}, "state_sha256": "a"*64,
              "files": {"review.json": raw}}
    page = render_review("Betatorquevirus", bundle)
    assert 'data-version="2026.1"' in page
    assert 'id="ignoredTab"' in page and 'id="saveIgnore"' in page
    assert 'data-digest="' + "a"*64 + '"' in page
    assert 'function createReviewIgnores(' in page
    assert 'data-digest=""' in render_review("Betatorquevirus", bundle | {"state_sha256": ""})


def test_shared_ignore_storage_scope_and_write_guards():
    result = run_node(CLIENT.read_text() + r"""
const assert=require('node:assert/strict'), crypto=require('node:crypto').webcrypto;
const genus='Betatorquevirus', version='2026.1', acc='AA100001';
const state=JSON.stringify({genus,target_version:version,generation:7});
const digest=require('node:crypto').createHash('sha256').update(state).digest('hex');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/betatorquevirus/review.html'};
const path='.github/requests/review-ignored/'+genus+'/'+version+'.json';
const url='https://api.github.com/repos/Laubscher/Anelloviruses/contents/';
let token='', saved=null, writes=0, conflict=false, payload;
const auth={credential:()=>token,account:()=>token?'curator':''};
function response(status,data){return {status,ok:status>=200&&status<300,json:async()=>data}}
const file=value=>response(200,{type:'file',encoding:'base64',sha:'d'.repeat(40),content:Buffer.from(value).toString('base64')});
async function fetch(endpoint,opts){
  assert.equal(opts.redirect,'error');
  if (!token) assert.equal(opts.headers.Authorization,undefined);
  if (opts.method==='PUT'){
    assert.equal(endpoint,url+path);
    assert.equal(opts.headers.Authorization,'Bearer fake');
    payload=JSON.parse(opts.body);
    assert.equal(payload.branch,'dev');
    assert.equal(payload.sha,saved?'d'.repeat(40):undefined);
    if(conflict)return response(409,{});
    writes++;
    saved=JSON.parse(Buffer.from(payload.content,'base64').toString());
    return response(200,{commit:{sha:'d'.repeat(40)},content:{path}});
  }
  if(endpoint===url+'candidates/'+genus+'/state.json?ref=dev')return file(state);
  if(endpoint===url+path+'?ref=dev'&&saved)return file(JSON.stringify(saved));
  return response(404,{});
}
function board(fields={},where=location){
 return createReviewIgnores({genus,version,digest,auth,...fields},{location:where,crypto,fetch});
}
(async()=>{
 const b=board();
 assert.deepEqual([...await b.load()],[]);
 await assert.rejects(b.save(acc,true),/Connect/);
 token='fake';
 assert(!board({version:'../bad'}).available());
 assert(!board({},{...location,origin:'https://example.com'}).available());
 await assert.rejects(b.save('../bad',true),/Invalid/);
 assert.deepEqual([...await b.save(acc,true)],[acc]);
 assert(!JSON.stringify(saved).includes('fake'));
 token='';
 assert.deepEqual([...await board().load()],[acc]);
 assert.deepEqual([...await board({version:'2026.2'}).load()],[]);
 token='fake';
 saved.ignored.push('BB100001');
 await assert.rejects(board({digest:'0'.repeat(64)}).save(acc,false),/changed/);
 conflict=true;
 await assert.rejects(b.save(acc,false),/changed/);
 assert.equal(writes,1);
 conflict=false;
 assert.deepEqual([...await b.save(acc,false)],['BB100001']);
 assert.equal(writes,2);
 saved.target_version='2026.2';
 await assert.rejects(b.load(),/version/);
 console.log(JSON.stringify({writes}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")
    assert result == {"writes": 2}


def test_ignored_and_unfinished_cases_survive_publication(quality_repo, tmp_path):
    from scanellome_db.candidate_cycle import candidate_cycle
    from scanellome_db.candidate_state import load_candidate

    repo, previous = quality_repo
    ignored = repo.root / ".github/requests/review-ignored" / GENUS / "2026.1.json"
    ignored.parent.mkdir(parents=True)
    ignored.write_text(json.dumps(dict(schema="scanellome-ignored-reviews-v1",
                                       genus=GENUS, target_version="2026.1", ignored=["XY123451"])))
    (repo.fasta / f"{GENUS}_2026.1.fasta").write_bytes(previous["files"]["representatives.fasta"])
    result = candidate_cycle(repo, [GENUS], tmp_path / "following", refresh_only=True)
    assert result["status"] == "ready"
    new = load_candidate(repo, GENUS)
    assert new["state"]["target_version"] == "2026.2"
    assert 'data-version="2026.2"' in render_review(GENUS, new)
    assert not ignored.with_name("2026.2.json").exists()
    ledger = json.loads(new["files"]["review.json"])
    for acc in ["XY123451", "XY123453"]:
        rows = [r for r in ledger["records"].values() if r["accession"] == acc]
        assert rows and all(r["status"] == "open" for r in rows)
        for row in rows:
            path = row["sequence_file"]
            if not path:
                assert row["metadata_only"] and row["kinds"] == ["download"]
                assert row in json.loads(previous["files"]["review.json"])["records"].values()
                continue
            assert new["files"][path] == previous["files"][path]
