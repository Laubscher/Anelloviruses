"""Public tree methods and omissions."""

from pathlib import Path
import json
import shutil
import subprocess

import pytest


def test_filtered_tree_describes_only_included_tips():
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    client = (Path(__file__).parents[1] / "scanellome_db/visualization/client.js").read_text()
    methods = client[client.index("function treeReview("):client.index("async function decompress(")]
    escape = client[client.index("function escapeHTML("):client.index("function save(")]
    code = r"""
const document={createElement(){return {get innerHTML(){return this.textContent.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;')}}}};
const preview=false,traits={groups:new Map()},elements={},el=id=>elements[id]??={};
const record={name:'Alphatorquevirus',revision:'a'.repeat(40),version:'2026.1',repVersion:'2026.1',
 species:{homin1:3},n:3,unique:3,r:1,aligner:'7',method:'auto',fasttree:'2'};
setInfo(record);
const original=el('genusMethods').innerHTML;
record.review={database_files:5,omitted_files:2,released_representatives:2,omitted_representatives:['AC1'],
 acg_starts:2,with_x:1,exclusions:[
  {accession:'AC1',code:'blocked_accession',detail:'Private remarks'},
  {accession:'AC1',code:'orf1_frame'},
  {accession:'<b>AC2</b>',code:'<script>'}
 ]};
setInfo(record);
console.log(JSON.stringify([original,el('genusMethods').innerHTML]));
"""
    original, filtered = json.loads(subprocess.check_output(["node", "-e", escape + methods + code], text=True))
    assert "Complete genus tree" in original and "<details>" not in original
    assert "Complete genus tree" not in filtered
    assert "3 accessions from 5 individual FASTA files" in filtered
    assert "Stars mark 1 of 2" in filtered
    assert "ACG" in filtered and "(X)" in filtered
    assert "<details><summary>Entries omitted" in filtered
    assert filtered.count("AC1 (representative)") == 1
    assert "Blocked in the accession registry, Incomplete reading frame" in filtered
    assert "&lt;b&gt;AC2&lt;/b&gt;" in filtered and "&lt;script&gt;" in filtered
    assert "Private remarks" not in filtered
