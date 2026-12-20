from test_group_ui import HERE, run_js


def test_hover_prioritizes_isolate_and_keeps_date_precision():
    ui = (HERE / 'ui.html').read_text()
    helpers = (ui[ui.index('const scanTips='):ui.index('const scanDiffs=')] +
               ui[ui.index('function scanHost('):ui.index('function scanSample(')])
    rows = run_js("""
const node={name:'XY001',node_attrs:{
 isolate:{value:'Sample 1'},representative:{value:'Representative'},group:{value:'E'},
 genotype:{value:'E3'},species:{value:'homin3'},ictv:{value:'Recognized'},
 host:{value:'Homo_sapiens'},country:{value:'Italy'},collection_date:{value:'8-Feb-2021'}}};
const window={SCAN_DATA:{tree:node,meta:{}}},scanIsHeld=()=>false,scanMultiple=()=>false,scanNewAccessions=new Set();
const React={createElement:(tag,props,...children)=>children.flat()};
""" + helpers + """
const hover=()=>window.scanTipInfo(React,node,'isolate',node.name,{}).flat(Infinity).filter(Boolean);
const records=[hover()];
window.scanExemplars=new Set([node.name]);
const marked=hover();
node.node_attrs.collection_date.value='2021';
node.node_attrs.ictv.value='Not recognized';
node.node_attrs.representative.value='Other accession';
records.push(hover());
delete node.node_attrs.collection_date;
delete node.node_attrs.ictv;
records.push(hover());
node.node_attrs.country.value='NA';
records.push(hover());
records.push(marked);
console.log(JSON.stringify(records));
""")
    assert rows[0] == [
        'Sample 1', ' ★', 'Accession', 'XY001', 'Species', 'homin3 (ICTV=True)',
        'Genotype', 'E3', 'Host', 'Homo sapiens', 'Origin', 'Italy, 2021-02-08', 'Group', 'E',
    ]
    assert 'Italy, 2021' in rows[1] and 'homin3 (ICTV=False)' in rows[1] and ' ★' not in rows[1]
    assert 'Italy' in rows[2] and 'homin3 (ICTV=Unknown)' in rows[2]
    assert 'Origin' not in rows[3]
    assert rows[4] == ['Sample 1', ' ★ E', *rows[0][2:]]
    assert all(' ★ E' not in row for row in rows[1:4])


def test_cluster_members_require_current_unambiguous_snapshot():
    source = (HERE / 'client.js').read_text()
    lookup = source[source.index('const memberIndexes='):source.index('window.scanLoadChanges=')]
    result = run_js("""
const window={},serial=4,context={
 generation:9,schema:'scanellome-candidate-annotation-context-v1',genus:'Demo',state_sha256:'hash',
 clusters:{A1:{representative:'A1',members:['A1','A2'],count:2},
 B1:{representative:'B1',members:['B1','B2'],count:2},
 C1:{representative:'C1',members:['C1','B2'],count:2}}};
const published={generation:9,state_sha256:'hash',status:'current'};
const view={name:'Demo',candidate_publication:published,annotation_context:context};
let preview=true;
""" + lookup + """
const get=window.scanGetCluster;
const first=get(4,'A1'),second=get(4,'A2'),stale=get(3,'A1');
get(4,'A1').members.pop();
const ambiguous=['B1','B2','C1','missing'].map(key=>get(4,key));
published.status='outdated';const old=get(4,'A2');
published.status='current';published.state_sha256='other';const replaced=get(4,'A2');
published.state_sha256='hash';preview=false;const released=get(4,'A2');
preview=true;delete view.annotation_context;
console.log(JSON.stringify({first,second,untouched:context.clusters.A1.members,missing:get(4,'A2'),
 stale,ambiguous,old,replaced,released}));
""")
    assert result['first'] == result['second'] == {'representative': 'A1', 'members': ['A1', 'A2']}
    assert result['untouched'] == ['A1', 'A2']
    assert result['ambiguous'] == [None] * 4
    assert all(result[k] is None for k in ('missing', 'stale', 'old', 'replaced', 'released'))
