"""Full candidate trees link to the alignment available in the matching group."""

from test_group_ui import HERE, run_js


def test_full_tree_links_to_available_group_and_preserves_individual_withdrawal():
    script = (HERE / "curation_client.js").read_text()
    result = run_js(script + """
const location={origin:'https://laubscher.github.io',pathname:'/Anelloviruses/candidates/gammatorquevirus-whole.html'};
const nodes={},el=id=>nodes[id]??=element();
function element(){
 return {value:'',options:[],children:[],dataset:{},querySelectorAll:()=>[],
         querySelector:key=>el(key),classList:{toggle(){}},showModal(){},
         append(...items){this.children.push(...items)},
         replaceChildren(...items){this.children=items},add(o){this.options.push(o)}};
}
const document={createElement:element,createDocumentFragment:element};
const Option=function(label,value){return {label,value}};
function addEventListener(){}
const record={name:'Gammatorquevirus',version:'2026.1',preview:{whole_tree:true},
 json:{tree:{name:'AC1'}},
 candidate_publication:{generation:4,status:'current',state_sha256:'test',groups:[{group:'B',status:'current'}]},
 curation_context:{state_sha256:'test',starts:{AC1:[]},eligible:{AC1:['B','homidi1']},withdrawn:[],cases:{}}};
const dialog=mountCandidateCuration({el,publicPage:true,getRecord:()=>record},
 {sharedClient:()=>({account:()=>true})});
dialog.open('AC1');
const action=el('curationAction'),link=el('startLoading').children[1];
const edit=action.value,disabled=el('curationConfirm').disabled;
action.value='withdraw';action.onchange();
const ids=el('curationAccessions').value,withdraw=el('curationApproval').textContent;
record.candidate_publication.groups[0].status='unavailable';
action.value='revise_start';action.onchange();
el('startAccession').onchange();
console.log(JSON.stringify({edit,disabled,href:link.href,ids,withdraw,
 unavailable:el('startLoading').textContent.includes('unavailable'),
 group:startInGroup({preview:{group:'B'}}),
 aligned:startInGroup({...record,fasta:{codons:'nt',aa:'aa'}})}));
""")
    assert result == {
        "edit": "revise_start", "disabled": True, "href": "gammatorquevirus-b.html",
        "ids": "AC1", "withdraw": "Confirm exclusion of AC1.", "unavailable": True,
        "group": False, "aligned": False,
    }
