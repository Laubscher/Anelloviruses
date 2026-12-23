"""Local suggestions are independent of length and reported completeness."""

from base64 import b64encode
from copy import deepcopy
import csv
from hashlib import sha256
import re

from scanellome_db.unclassified_view import render
from test_group_ui import run_js


def listing():
    study = dict(study_label="Sample & study", reported_genus="Example", doi="10.1234/study")
    return [
        dict(accession="XY123456", version="XY123456.2", length=1500, isolate="<script>",
             study=dict(study, genbank_orf1_nt="1500", partial="0")),
        dict(accession="AB123456", version="AB123456.1", length=1800,
             study=dict(study, genbank_orf1_nt="1815", partial="1")),
        dict(accession="CD123456", length=1799),
    ]


def test_advisory_retains_short_rows_and_separates_reported_partial():
    rows = listing()
    original = deepcopy(rows)
    page = render(rows)
    assert rows == original
    assert '3 ORF1 sequences' in page and 'Unclassified.fasta' in page
    assert '2 below 1,800 nt' in page and page.count('>Short</small>') == 2
    assert '1 reported as partial' in page and 'a partial ORF1 of 1,815 nt' in page
    assert 'data-length="1500" data-short="yes" data-partial="no"' in page
    assert 'data-length="1800" data-short="no" data-partial="yes"' in page
    assert 'data-version="CD123456" data-length="1799" data-short="yes" data-partial="unknown"' in page
    assert 'Sample &amp; study' in page and '&lt;script&gt;' in page
    assert page.count('<input ') == 6 and page.count('<textarea ') == 3
    assert 'aria-label="Genus for XY123456.2"' in page and 'value="Example"' not in page


def test_script_is_authorized_by_hash_only_and_empty_page_has_no_controls():
    page = render(listing())
    script, = re.findall(r'<script>(.*?)</script>', page, re.S)
    digest = b64encode(sha256(script.encode()).digest()).decode()
    assert f"default-src 'none'; script-src 'sha256-{digest}';" in page
    assert "form-action 'none'" in page
    assert not any(api in script for api in ("fetch(", "XMLHttpRequest", "localStorage", "sessionStorage"))
    empty = render([])
    assert 'No ORF1 sequences' in empty and '<script' not in empty and 'export-review' not in empty


def test_filter_keeps_hidden_suggestions_and_exports_all_original_versions():
    script, = re.findall(r'<script>(.*?)</script>', render(listing()), re.S)
    result = run_js(r"""
const target = data => ({addEventListener(event, cb) { this[event] = cb; }, ...data});
function row(accession, version, length, short, partial) {
  return target({dataset:{accession, version, length, short, partial}, summary:{},
    inputs:[{value:''}, {value:''}, {value:''}],
    querySelectorAll(){ return this.inputs; }, querySelector(){ return this.summary; }});
}
const rows = [row('XY123456','XY123456.2','1500','yes','no'),
              row('AB123456','AB123456.1','1800','no','yes')];
const filter = target({value:'all'}), button = target({}), status = {}, toolbar = {hidden:true};
const controls = {'show-records':filter, shown:status, 'export-review':button, 'review-controls':toolbar};
const link = {click(){this.clicked = true;}, remove(){}};
const document = {querySelectorAll(){return rows;}, getElementById(id){return controls[id];},
                  createElement(){return link;}, body:{append(){}}};
let text;
class Blob { constructor(parts){text = parts.join('');} }
const URL = {createObjectURL(){return 'blob:local';}, revokeObjectURL(){}};
const setTimeout = fn => fn();
""" + script + r"""
const all = status.textContent;
filter.value = 'short'; filter.change();
const short = rows.map(r => r.hidden);
rows[0].inputs[0].value = '  Proposed genus  ';
rows[0].inputs[1].value = 'Example species';
rows[0].inputs[2].value = '  =check\t"label"\nagain';
rows[0].input();
filter.value = 'partial'; filter.change();
button.click();
console.log(JSON.stringify({all, short, partial:rows.map(r=>r.hidden), shown:status.textContent,
  toolbar, draft:rows[0].summary.textContent, text, link}));
""")
    assert result["toolbar"]["hidden"] is False and result["all"] == "2 of 2 shown"
    assert result["short"] == [False, True] and result["partial"] == [True, False]
    assert result["shown"] == "1 of 2 shown" and result["draft"] == "Edit draft"
    assert result["link"]["clicked"] and result["link"]["download"] == "Unclassified-review.tsv"
    header, first, second = csv.reader(result["text"].splitlines(), delimiter="\t")
    assert header == ["accession", "accession_version", "length_nt", "below_1800_nt", "reported_partial",
                      "suggested_genus", "suggested_species", "note"]
    assert first == ["XY123456", "XY123456.2", "1500", "yes", "no", "Proposed genus",
                     "Example species", """'=check "label" again"""]
    assert second == ["AB123456", "AB123456.1", "1800", "no", "yes", "", "", ""]
