"""Offline taxonomy viewer tests using only fictional metadata."""

import base64
import csv
import hashlib
import json
import re
import shutil
import subprocess

import pytest

from scanellome_db.mirror_view import COLUMNS, write_view


ROW = ["Demo01", "ReportedOne", "Example host", "ListedTwo", "ProposedThree",
       "external", "custom status", "check spelling", "Example audit", "PENDING", "Review", "Unclassified"]


def report(tmp_path, rows, columns=COLUMNS):
    source = tmp_path / "metadata.tsv"
    output = tmp_path / "audit.html"
    with source.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(columns)
        writer.writerows(rows)
    before = source.read_bytes()
    write_view(output, source)
    assert source.read_bytes() == before
    return output.read_text(encoding="utf-8")


def payload(page):
    return json.loads(page.split('id="audit">')[1].split("</script>")[0])


def test_inert_metadata_and_local_policy(tmp_path):
    row = ROW.copy()
    row[8] = '</script><script>alert("oops")</script>'
    page = report(tmp_path, [row])
    assert row[8] not in page
    assert payload(page) == {"fields": list(COLUMNS), "rows": [row]}
    assert "default-src 'none'" in page
    assert all(token not in page for token in ("innerHTML", "fetch(", "http:", "https:"))
    for tag in ("style", "script"):
        text = page.split(f"<{tag}>")[1].split(f"</{tag}>")[0]
        digest = base64.b64encode(hashlib.sha256(text.encode()).digest()).decode("ascii")
        assert f"{tag}-src 'sha256-{digest}'" in page


def test_empty_audit(tmp_path):
    assert payload(report(tmp_path, []))["rows"] == []


@pytest.mark.parametrize(("columns", "row"), [
    (COLUMNS + ("sequence",), ROW + [""]),
    (COLUMNS, ROW + ["extra field"]),
    (COLUMNS, ROW[:-1]),
    (COLUMNS, ROW[:5] + ["unexpected"] + ROW[6:]),
])
def test_refuse_non_metadata_schema(tmp_path, columns, row):
    with pytest.raises(ValueError):
        report(tmp_path, [row], columns)
    assert not (tmp_path / "audit.html").exists()


def test_browser_logic_with_fictional_rows(tmp_path):
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    rows = [ROW, ["Demo02", "", "", "", "", "unresolved", "", "", "", "PENDING", "", "Unclassified"]]
    rows += [[f"Test{i}", "TestGenus", "Declared", "", "", "catalogue", "custom status", "", "", "NAMED", "", "TestGenus"]
             for i in range(30)]
    page = report(tmp_path, rows)
    setup = r"""
const assert = require("node:assert/strict");
let exported;
const element = () => ({
  children:[], value:"", dataset:{}, append(el){ this.children.push(el); },
  replaceChildren(){ this.children=[]; }, remove(){}, addEventListener(){}, click(){}
});
const elements = Object.fromEntries(IDS.map(id => [id,element()]));
const document = {createElement:element, getElementById:id=>elements[id]};
const Blob = class { constructor(parts){ exported=parts.join(""); } };
const URL = {createObjectURL:()=>"local", revokeObjectURL(){}};
const setTimeout = () => {};
elements.audit.textContent = JSON.stringify(DATA);
""".replace("IDS", json.dumps(re.findall(' id="([a-z]+)"', page))).replace("DATA", json.dumps(payload(page)))
    assertions = r"""
assert.equal($("records").children.length,25);
$("next").onclick();
assert.equal($("records").children.length,7);
for(const name of ["reportedone","listedtwo","proposedthree"]){
  $("genus").value=name; filter();
  assert.deepEqual(matches,[rows[0]]);
  assert.equal(page,0);
}
$("genus").value="";
$("accession").value="demo0"; filter();
assert.equal(matches.length,2);
function choose(id,label) {
  $(id).value = $(id).children.find(option=>option.textContent===label).value;
  filter();
}
choose("decision","PENDING");
$("attention").value="review"; filter();
assert.deepEqual(matches,[rows[0]]);
$("decision").value=$("attention").value="";
choose("host","Not supplied");
assert.deepEqual(matches,[rows[1]]);
choose("status","custom status");
assert.equal(matches.length,0);
assert.equal($("download").disabled,true);
$("accession").value=$("host").value="";
choose("scope","catalogue");
assert.equal(matches.length,30);
$("download").onclick();
assert.equal(exported.trimEnd().split("\n").length,31);
assert(!exported.includes("Demo01"));
assert.equal(tsvCell("=formula"),"'=formula");
assert.equal(tsvCell("\t +test"),"'  +test");
assert.equal(tsvCell('a"b\nc'),'"a""b c"');
"""
    js = page.split("<script>")[1].split("</script>")[0]
    result = subprocess.run(["node"], input=setup + js + assertions, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
