"""Accepted reference warnings remain visible outside the active review queue."""

from pathlib import Path

import pytest

from scanellome_db.candidate_pages import render_review
from scanellome_db.candidate_state import json_bytes, sha
from test_annotation_ui import run_node
from test_review_alignment import GENUS, example


def accepted(genus, acc, decision="accepted"):
    return dict(accession=acc, genus=genus, ictv_species=genus + " homini1",
                decision=decision, reason="ambiguity_over_0.5pct",
                sequence_sha256="a" * 64, justification="Curator <verified> & accepted")


def test_reference_decisions_are_scoped_read_only_and_separate_from_holds():
    bundle, (key, row) = example()
    row.update(reasons=["candidate_qc:short_n_terminus"],
               prior_holds=[dict(reasons=["group_reference_review=XY777777"])])
    raw = json_bytes(dict(genus=GENUS, records={key: row}))
    bundle["files"]["review.json"] = raw
    bundle["state"]["review_sha256"] = sha(raw)
    bundle["accepted_references"] = {
        "XY777777": accepted(GENUS, "XY777777"),
        "XY777778": accepted("Betatorquevirus", "XY777778"),
        "XY777779": accepted(GENUS, "XY777779", "revoked"),
    }
    page = render_review(GENUS, bundle)
    assert '<details id="referenceAlerts">' in page
    assert "1 accepted" in page and "Informational only" in page
    assert "Ambiguity above 0.5%" in page and "a" * 64 in page
    assert "Curator &lt;verified&gt; &amp; accepted" in page
    assert "XY777778" not in page and "XY777779" not in page
    assert 'Open <b>1</b>' in page and 'data-acc="XY777777"' not in page
    assert "<span>Active reasons</span><code>candidate_qc:short_n_terminus" in page
    assert "<span>Previous reasons</span><code>group_reference_review=XY777777" in page
    assert "XY777777" not in page.split("<script>")[1]


@pytest.mark.parametrize("genus", [GENUS, "Betatorquevirus", "Gammatorquevirus"])
def test_stale_review_explicitly_disables_curation_but_keeps_read_access(genus):
    bundle, _ = example()
    bundle["review_outdated"] = True
    page = render_review(genus, bundle)
    status = page.split('<p id="syncStatus"', 1)[1].split("</p>", 1)[0]
    assert "hidden" not in status and "Curation actions are temporarily unavailable" in status
    assert "out of sync with the dev branch" in status
    assert 'data-digest=""' in page
    assert 'data-remove="' not in page and 'data-assignment="' not in page
    assert 'data-accept="' not in page and 'data-original="' not in page
    assert 'download href="review.tsv"' in page and 'class="inspect ui"' in page
    if genus == GENUS:
        assert 'data-alignment="' in page


def test_hosted_review_checks_the_full_candidate_digest_before_showing_controls():
    client = Path(__file__).parents[1] / "scanellome_db/visualization/review_ignored.js"
    assert run_node(client.read_text() + r"""
const assert=require('node:assert/strict'), crypto=require('node:crypto').webcrypto;
const genus='Betatorquevirus',version='2026.1';
const state={genus,target_version:version,generation:1};
const digest=require('node:crypto').createHash('sha256').update(JSON.stringify(state)).digest('hex');
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/betatorquevirus/review.html'};
let calls=0;
const auth={credential:()=>'',account:()=>''};
async function fetch(endpoint,opts){
  calls++;
  assert.equal(opts.method,'GET');
  assert.equal(opts.headers.Authorization,undefined);
  assert(endpoint.endsWith('/candidates/Betatorquevirus/state.json?ref=dev'));
  return {status:200,ok:true,json:async()=>({type:'file',encoding:'base64',sha:'d'.repeat(40),
    content:Buffer.from(JSON.stringify(state)).toString('base64')})};
}
(async()=>{
 const fields={genus,version,digest,auth};
 const client=createReviewIgnores(fields,{location,crypto,fetch});
 assert(await client.isCurrent());
 state.generation=2;
 assert(!await client.isCurrent());
 state.generation=1;
 state.other='changed';
 assert(!await client.isCurrent());
 const offline=createReviewIgnores(fields,{location:{origin:'file:'},crypto,fetch});
 assert(!await offline.isCurrent());
 console.log(JSON.stringify({calls}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")=={"calls":3}
