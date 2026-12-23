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


def test_projected_membership_is_separate_from_editable_clusters(tmp_path):
    import json
    from scanellome_db.cluster_view import from_pages

    def sha(raw):
        return hashlib.sha256(raw).hexdigest()

    genus = 'Hetorquevirus'
    rows = {'EX001': 'ATGGCTTAA', 'EX002': 'ATGGCCTAA', 'EX003': 'ATGGCATAA'}
    data = ''.join(f'>{key},GENUS={genus},GROUP=n/a,SPECIES=Unclassified,GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=False\n{seq}\n'
                   for key, seq in rows.items()).encode()
    links = {'EX001': 'EX001', 'EX002': 'EX001', 'EX003': 'EX003'}
    snapshot = dict(curation_overlay=sorted(links), curation_links=links, representatives=['EX001','EX003'],
                    sha256=sha(data))
    raw = json.dumps(snapshot).encode()
    (tmp_path / 'tree_snapshot.json').write_bytes(raw)
    (tmp_path / 'all_sequences.fasta').write_bytes(data)
    state = dict(tree_snapshot_sha256=sha(raw), all_sequences_sha256=sha(data))
    context = {'clusters': {}}
    tree = dict(proposed_metadata={k: {} for k in rows}, annotation_context=context)
    attach(tree, from_pages(tmp_path, genus, state, None))
    assert tree['projected_clusters']['EX001'] == dict(representative='EX001', count=2, members=['EX001', 'EX002'])
    assert tree['projected_clusters']['EX003']['members'] == ['EX003']
    assert tree['cluster_orf1']['EX002']['nt'] == (8, 9)
    assert context == {'clusters': {}}
    (tmp_path / 'tree_snapshot.json').write_bytes(raw + b'\n')
    attach(tree, from_pages(tmp_path, genus, state, None))
    assert 'projected_clusters' not in tree and 'nt' not in tree['cluster_orf1']['EX002']
    attach(tree, None)
    assert 'cluster_orf1' not in tree and 'projected_clusters' not in tree


def test_mixed_display_keeps_the_editable_cluster_intact():
    rows = {k: ('ATGGCTTAA', {'GROUP': 'n/a'}) for k in ['EX1', 'EX2', 'EX3']}
    snapshot = dict(curation_overlay=['EX3'], curation_links={'EX3':'EX1'}, representatives=['EX1'])
    source = catalogue('Hetorquevirus', rows, snapshot=snapshot)
    editable = dict(members=['EX1', 'EX2'], count=2, representative='EX1')
    tree = dict(proposed_metadata=rows, annotation_context=dict(clusters={'EX1':editable}))
    attach(tree, source)
    assert tree['projected_clusters']['EX1']['members'] == ['EX1','EX2','EX3']
    assert editable['members'] == ['EX1','EX2'] and editable['count'] == 2
    tree['proposed_metadata'] = {'EX1': {}, 'EX2': {}}
    attach(tree, source)
    assert 'projected_clusters' not in tree


def test_projected_lookup_from_both_tips_respects_candidate_version():
    js = (HERE / 'client.js').read_text()
    lookup = js[js.index('const memberIndexes='):js.index('window.scanLoadChanges=')]
    result = run_js("""
const serial=1,preview=true,window={},context={
 schema:'scanellome-candidate-annotation-context-v1',genus:'Demo',generation:6,state_sha256:'v',clusters:{}};
const view={name:'Demo',annotation_context:context,candidate_publication:{status:'current',state_sha256:'v',generation:6},
 cluster_orf1:{A1:{},A2:{}},projected_clusters:{A1:{representative:'A1',count:2,members:['A1','A2']}}};
""" + lookup + """
const get=window.scanGetCluster,rep=get(1,'A1'),member=get(1,'A2'),old=get(0,'A1');
get(1,'A2').members.pop();
view.candidate_publication.generation++;
console.log(JSON.stringify({rep,member,old,stale:get(1,'A1'),editable:context.clusters}));
""")
    assert result['rep'] == result['member'] == dict(representative='A1', members=['A1','A2'], projected=True)
    assert result['old'] is result['stale'] is None and result['editable'] == {}
