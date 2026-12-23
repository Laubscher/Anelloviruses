"""Review interface keeps manual changes separate from confirmed classifications."""
import base64
from hashlib import sha256
import json
from pathlib import Path
import re

from scanellome_db.unclassified_view import render
from test_group_ui import run_js


CLIENT = (Path(__file__).parents[1] / "scanellome_db/unclassified_client.js").read_text()
CONTEXT = dict(release="2026.2", revision="a"*40, genera=["Alphatorquevirus"], catalogue=[], receipts={})
SOURCE = dict(accession="AA001", version="AA001.1", length=2000, token="c"*64,
              current=dict(status="open", metadata=dict(host="Updated host")),
              original=dict(host="Original host"), nt="ATGAAATAG", aa="MK*",
              genus_hint=dict(genus="Alphatorquevirus", method="clade", reference_count=4),
              study=dict(doi="10.0001/test", study_label="Gelada TTV", partial="0"))


def test_review_shell_keeps_tokens_out_of_preview_and_escapes_payload():
    for preview in (True, False):
        rows = [dict(SOURCE, isolate='</script><script>stub()</script>')]
        html = render(rows, context=dict(CONTEXT, preview=preview))
        data, = re.findall(r'<script type="application/json" id="config">(.*?)</script>', html, re.S)
        assert json.loads(data)["rows"][0]["isolate"] == rows[0]["isolate"]
        assert "<" not in data
        js, = re.findall(r'<script>(.*?)</script>', html, re.S)
        digest = base64.b64encode(sha256(js.encode()).digest()).decode()
        assert f"script-src 'sha256-{digest}'" in html
        assert "Published databases" in html and "SCANellome <span>Database" in html
        assert ('id="githubSignIn"' in html) is not preview
        assert ('id="githubToken"' in html) is not preview
        assert ("connect-src 'none'" in html) is preview
        assert '@@' not in html


def simulate(body):
    return run_js(CLIENT+'\nconst api=unclassified, row='+json.dumps(SOURCE)+',context='+json.dumps(CONTEXT)+';\n'+body)


def test_species_comparisons_are_searchable_and_never_change_the_saved_classification():
    result = simulate(r"""
row.genus_hint.identity_refresh_pending=true;
const pending=api.speciesNotice(row);
const saved=api.speciesNotice({...row,current:{status:'resolved',species:'Saved_name'}});
const excluded=api.speciesNotice({...row,current:{status:'excluded'}});
const guide=api.speciesNotice({...row,identities:[{reference:'Guide001'}]});
const statuses=['multiple_species','single_species','exactly_69','no_hit','incomplete'];
const labels=statuses.map(status=>api.speciesNotice({...row,species_review:{status}}));
row.species_review={status:'multiple_species',hits:[{species:'Genus_name',reference:'XY4321'}]};
const matches=api.filter([api.prepare(row)],{search:'manual review Genus name XY4321'},'accession',false);
console.log(JSON.stringify({pending,saved,excluded,guide,labels,matches:matches.length,decision:api.value(row)}));
""")
    assert result["pending"] == "Species reassessment pending"
    assert not result["saved"] and not result["excluded"] and not result["guide"]
    assert result["labels"] == [
        "Multiple species matches - manual review required", "One species match - awaiting validation",
        "Best match exactly 69% - review required", "No match above 69%", "Species comparison incomplete",
    ]
    assert result["matches"] == 1
    assert not result["decision"]["species"] and not result["decision"]["genus"]


def test_recorded_review_is_searchable_separately_from_updated_species_evidence():
    result = simulate(r"""
row.review_reason='multiple_species';
row.species_review={status:'incomplete',hits:[]};
row.recombination={status:'signal',species:['Genus_first','Genus_second']};
const source=api.prepare(row);
const match=api.filter([source],{search:'multiple species Genus second',quality:'Recombination signal'},'accession',false);
row.recombination.status='no_signal';
console.log(JSON.stringify([match.length,api.speciesNotice(row),api.flags(row)]));
""")
    assert result == [1, "Species comparison incomplete", []]


def test_combinable_filters_search_and_download_do_not_use_tentative_assignment():
    result = simulate(r"""
const rows=[row,{...row,accession:'AA002',version:'AA002.1',length:1512,flags:['partial'],current:{status:'deferred'}}];
const source=rows.map(api.prepare), match=f=>api.filter(source,f,'length',false).map(r=>r.accession);
console.log(JSON.stringify({
 both:match({search:'TTV 10.0001/test alpha original'}),
 first:match({host:'Updated host',status:'open',genus:'Alphatorquevirus'}),
 only:match({status:'deferred',quality:'Short',lengthFilter:'short'}),
 none:match({status:'open',lengthFilter:'short'}),
 nt:api.download(rows,'nt'),aa:api.download(rows,'aa'),table:api.download([{...row,isolate:'=evil'}],'meta')
}));
""")
    assert result["both"] == ["AA002","AA001"]
    assert result["first"] == ["AA001"] and result["only"] == ["AA002"] and not result["none"]
    assert result["nt"].count('>') == result["aa"].count('>') == 2
    assert "ATGAAATAG" in result["nt"] and "MK*" in result["aa"]
    assert "Alphatorquevirus" not in result["nt"]
    assert "'=evil" in result["table"] and "Original host" in result["table"] and "Updated host" in result["table"]


def test_github_request_keeps_revision_and_recovers_identical_submissions():
    result = simulate(r"""
(async()=>{
 const id='01cc6761-aa61-46eb-9c62-6841f0deac13';
 const edit={accession:row.accession,token:row.token,action:'save',reason:'Shared provisional species',
  value:{...api.value(row),species:'GenusUnknown_sp1',provisional_species:true}};
 const indexed=new Map([[row.accession,row]]), drafts=new Map([[row.accession,edit]]);
 const payload=api.proposal(context,indexed,drafts,id);
 let stale=false;
 try{api.validEdit({...edit,token:'1'.repeat(64)},row)}catch{stale=true}
 const auth={credential:()=>'temporary',account:()=>'editor'},requests=[];
 let put;
 async function request(url,init){
  requests.push([url,init.method||'GET',init.credentials]);
  if(init.method==='PUT'){
   put=JSON.parse(init.body);
   return {ok:true,json:()=>({commit:{sha:'c'.repeat(40)}})};
  }
  if(!put)return {status:404};
  return {ok:true,json:()=>({type:'file',encoding:'base64',content:put.content})};
 }
 await api.submit(payload,auth,request);
 await api.submit(payload,auth,request);
 let conflict=false;
 try{await api.submit({...payload,revision:'1'.repeat(40)},auth,request)}catch{conflict=true}
 console.log(JSON.stringify({requests,stale,conflict,branch:put.branch,value:JSON.parse(atob(put.content))}));
})();
""")
    assert result["stale"] and result["conflict"] and result["branch"] == "dev"
    assert result["value"]["revision"] == CONTEXT["revision"] and "temporary" not in str(result["value"])
    assert result["value"]["edits"][0]["value"]["provisional_species"] is True
    assert [item[1] for item in result["requests"]] == ["GET","PUT","GET","GET"]
    assert all("/.github/requests/unclassified/" in url and credentials == "omit"
               for url, _, credentials in result["requests"])


def test_automatic_tree_preview_and_undo_are_separate_from_manual_species():
    result = simulate(r"""
const genus='Alphatorquevirus';
context.catalogue=[genus];
row.genus_hint.candidate=genus;
row.current.auto_projection=true;
const manual={action:'save',value:{...api.value(row),genus}};
const deferred={...row,current:api.decision(row,{action:'defer'}),history:[{before:row.current}]};
const saved={...row,current:api.decision(row,manual),history:[{before:row.current}]};
const empty={action:'save',value:{...api.value(row),metadata:{host:'Correction'}}};
console.log(JSON.stringify({
 initial:api.destination(context,row),
 removal:api.impact(context,row,empty),
 kept:api.impact(context,row,manual),
 stored:saved.current,
 suspended:api.destination(context,deferred),
 restored:api.destination(context,deferred,{action:'restore'}),
 undo:api.destination(context,saved,{action:'undo'}),
 external:api.destination({...context,genera:[genus,'Externalvirus']},row,{action:'save',value:{genus:'Externalvirus'}})
}));
""")
    assert result["initial"] == result["undo"] == result["restored"] == "Alphatorquevirus candidate tree (provisional)"
    assert result["removal"]["removal"] and not result["kept"]["removal"]
    assert result["suspended"] == "No candidate tree"
    assert result["external"] == "Externalvirus external FASTA"
    assert result["stored"]["status"] == "open" and result["stored"]["species"] == ""
    assert "auto_projection" not in result["stored"]


def test_batch_allows_shared_provisional_names_and_rejects_inconsistent_assignments():
    result = simulate(r"""
const second={...row,accession:'AA002'};
const byAcc=new Map([row,second].map(r=>[r.accession,r]));
const uuid='01cc6761-aa61-46eb-9c62-6841f0deac13';
context.species={Alphatorquevirus:['Alphatorquevirus_known']};
function batch(g1,g2,sp){
 const drafts=new Map();
 for(const [r,genus] of [[row,g1],[second,g2]]){
  const value={...api.value(r),genus,provisional_genus:!!genus&&!context.genera.includes(genus),
   species:sp,provisional_species:true};
  drafts.set(r.accession,{accession:r.accession,token:r.token,action:'save',reason:'Check',value});
 }
 try{return api.proposal(context,byAcc,drafts,uuid).edits.length}catch{return false}
}
console.log(JSON.stringify({
 unknown:batch('','','Sp_123'), shared:batch('NewGenus','NewGenus','Sp_123'),
 split:batch('Alphatorquevirus','NewGenus','Sp_123'), collision:batch('','','Alphatorquevirus_known')
}));
""")
    assert result == dict(unknown=2, shared=2, split=False, collision=False)


def test_notes_from_tree_can_keep_the_original_candidate_without_accepting_the_prediction():
    result = simulate(r"""
row.current.auto_projection=true;
const genus=row.genus_hint.candidate=row.genus_hint.genus;
context.catalogue=[genus];
const v={...api.value(row),note:'Checked'};
const edit={action:'save',reason:'Review',accession:row.accession,token:row.token,value:v,keep_projection:true};
api.validEdit(edit,row,context);
const where=api.destination(context,row,edit);
const bad={...edit,value:{...v,genus}};
let rejected=false;
try{api.validEdit(bad,row,context)}catch{rejected=true}
console.log(JSON.stringify([api.predicted(row),where,api.retain(row,v),rejected]));
""")
    assert result == ["Alphatorquevirus", "Alphatorquevirus candidate tree (provisional)", True, True]


def test_existing_screen_is_checked_before_a_manual_species_submission():
    result = simulate(r"""
row.review_reason='multiple_species';
const genus='Alphatorquevirus',sp=genus+'_example';
context.species={[genus]:[sp,genus+'_other']};
row.recombination={status:'incomplete',species:[genus+'-example',genus+'-second']};
function valid(species){
 const value={...api.value(row),genus,species};
 try{api.validEdit({accession:row.accession,token:row.token,action:'save',value,reason:'Checked'},row,context);return true}
 catch{return false}
}
const incomplete=[valid(''),valid(sp)];
row.recombination.status='no_signal';
console.log(JSON.stringify([...incomplete,valid(sp),valid(genus+'_other')]));
""")
    assert result == [True, False, True, False]
