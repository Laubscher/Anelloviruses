"""The ORF1 viewer works on the current candidate, independently of tree topology."""
import hashlib

from scanellome_db.cluster_view import attach, catalogue
from test_annotation_ui import PRELUDE, run_node
from test_group_ui import HERE, run_js


def test_terminal_codon_and_singletons_use_original_dna():
    records = {key: (sequence, {"GROUP": "n/a"}) for key, sequence in
               [("T1", "ATGTAG"), ("T2", "ACGTAR"), ("T3", "ATGATT"), ("T4", "ATGTAN")]}
    tree = {"proposed_metadata": {k: {} for k in records}}
    attach(tree, catalogue("Memtorquevirus", records))
    rows = tree["cluster_orf1"]
    assert [rows[key]["stop"] for key in records] == ["TAG", "TAR", "", ""]
    assert rows["T1"]["sha"] == hashlib.sha256(b"ATGTAG").hexdigest()
    attach(tree, None)
    assert "cluster_orf1" not in tree


def test_retains_one_sided_gaps_and_rejects_mismatched_cluster():
    js = (HERE / "cluster.js").read_text()
    outcome = run_js(js + r"""
const assert=require("node:assert/strict");
const both=['T1','T2'],f=">T1\n-A---CG\n>T2\n-AT--CA\n";
const aligned=orfTrim([...orfRows(f,both).values()]);
assert.throws(()=>orfRows(f+f,both));
assert.throws(()=>orfRows(f,['T3']));
assert.throws(()=>orfRows(f+'A',both));
console.log(JSON.stringify([aligned,orfDifferences(...aligned)]));
""")
    assert outcome == [["A-CG", "ATCA"],
                       {"gaps": [{"start": 1, "end": 2, "side": 0}], "substitutions": 1, "gapSites": 1}]


def test_browser_requires_single_confirmed_cluster_member():
    assert run_node(PRELUDE + r"""
(async()=>{
 const client=createCandidateAnnotationClient(context,{fetch,crypto});
 await client.connect(token);
 const chosen={field:'REPRESENTATIVE',representative:'AC1',value:'AC2',reason:'Reviewed ORF1'};
 for(const edits of [[{...chosen,value:'AC1'}],[{...chosen,value:'ZZ1'}],
                     [{...chosen,reason:' '}],[chosen,{representative:'AC1',value:'B1'}]]){
   await assert.rejects(client.submit(edits));
 }
 assert.equal(savedBody,null);
 await client.submit([chosen]);
 assert.equal(savedBody.branch,'dev');
 assert.deepEqual(JSON.parse(existing).edits,[{...chosen,cluster_sha256:'a'.repeat(64)}]);
 assert.equal(existing.includes(token),false);
 console.log(JSON.stringify({passed:true}));
})().catch(e=>{console.error(e);process.exitCode=1});
""")["passed"]
