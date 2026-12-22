"""Offline pair report tests with synthetic metadata and measurements."""

import base64
import csv
import hashlib
import json
import re
import shutil
import subprocess

import pytest

from scanellome_db.identity_view import COLUMNS, write_view


def pair(a, b, score=90, status="verified"):
    return [a, b, a[0], b[0], "species " + a, "species " + b, "member", "member", score, 100,
            f"{score}.000000", a[0] * 64, b[0] * 64, status]


def generate(tmp_path, pairs, *, stale=False):
    tsv, html = tmp_path / "pairs.tsv", tmp_path / "index.html"
    with tsv.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(COLUMNS)
        writer.writerows(pairs)
    write_view(html, tsv, genus="Synthetic", version="2026.2", method={"name": "A</script>B"},
               state_sha256="f" * 64, stale=stale)
    return html.read_text(encoding="utf-8")


def data(page):
    return json.loads(page.split('id="data">')[1].split("</script>")[0])


def test_identity_view_is_self_contained_and_safe(tmp_path):
    malicious = '</script><script>alert("oops")</script>'
    rows = [pair("a1", "b2"), pair("a1", "c3", 0, "incomplete_panel")]
    rows[0][5] = malicious
    page = generate(tmp_path, rows, stale=True)
    assert malicious not in page and "A</script>B" not in page
    assert "https:" not in page and "http:" not in page and "innerHTML" not in page
    source = page.split("<script>")[1].split("</script>")[0]
    digest = base64.b64encode(hashlib.sha256(source.encode()).digest()).decode()
    assert f"script-src 'sha256-{digest}'" in page
    payload = data(page)
    assert payload["records"][1][2] == malicious
    assert payload["stale"] is True
    assert len(payload["records"]) == 3
    assert payload["left"] == [0, 0] and payload["right"] == [1, 2]
    assert payload["incomplete"] == [0, 1]
    assert payload["micropct"] == [90_000_000, 0]


def test_identity_view_all_role_combinations_and_precision(tmp_path):
    rows = [pair("a1", "b2"), pair("a1", "c3"), pair("c3", "d4")]
    rows[0][6:8] = ["representative", "representative"]
    rows[1][6] = "representative"
    rows[2][8:11] = [2, 3, "66.666667"]
    payload = data(generate(tmp_path, rows))
    assert [r[3] for r in payload["records"]] == ["representative", "representative", "member", "member"]
    assert payload["micropct"][-1] == 66_666_667


def test_identity_view_no_measurements(tmp_path):
    payload = data(generate(tmp_path, []))
    assert not payload["left"] and not payload["right"] and not payload["records"]
    assert payload["stale"] is False


def test_identity_view_rejects_conflicting_metadata(tmp_path):
    rows = [pair("a1", "b2"), pair("c3", "a1")]
    rows[1][5] = "different species"
    with pytest.raises(ValueError, match="Inconsistent identity metadata"):
        generate(tmp_path, rows)


def test_identity_view_filters_matrix_paging_and_export(tmp_path):
    if not shutil.which("node"):
        pytest.skip("Node.js not installed")
    rows = [pair("a1", "b2", 90), pair("c3", "a1", 0, "incomplete_panel"), pair("b2", "c3", 99)]
    rows.extend(pair("d4", "e" + str(n), 80) for n in range(40))
    page = generate(tmp_path, rows)
    source = page.split("<script>")[1].split("</script>")[0]
    ids = re.findall(r' id="([a-zA-Z0-9]+)"', page)
    setup = """
const assert = require("node:assert/strict");
const element = () => ({
  children:[], value:"", validity:{valid:true}, style:{},
  append(el){ this.children.push(el); }, replaceChildren(){ this.children = []; },
  remove(){}, setAttribute(){}, addEventListener(){}
});
const document = {createElement:element, getElementById:id => elements[id]};
const elements = Object.fromEntries(IDS.map(id=>[id,element()]));
elements.data.textContent = JSON.stringify(PAYLOAD);
elements.sort.value = "high";
""".replace("IDS", json.dumps(ids)).replace("PAYLOAD", json.dumps(data(page)))
    assertions = r"""
assert.equal($("rows").children.length,40);
assert.equal(selection[0],2);
$("next").onclick();
assert.equal($("rows").children.length,3);
$("first").value="SpEcIeS a1"; $("group1").value="a";
$("second").value="C3"; $("group2").value="c";
$("max").value="0"; $("status").value="1"; update();
assert.deepEqual([...selection],[1]);
assert.equal(page,0);
assert.equal(tsvRow(1), EXPECTED);
assert.equal(tsvCell("=formula"),"'=formula");
$("first").value=$("second").value=$("group1").value=$("group2").value="";
$("status").value=""; $("max").value="95"; $("sort").value="source"; update();
const {keys,cells} = matrixRows(selection);
const cell = (a,b) => cells[keys.indexOf(a)][keys.indexOf(b)];
assert.equal(cell(0,2),1);
assert.equal(cell(2,0),1);
assert.equal(cell(1,2),-1);
assert.equal(cell(0,3),null);
$("grid").onclick();
assert.equal($("matrix").hidden,false);
assert.equal($("pairs").hidden,true);
$("min").value="99"; update();
assert.equal($("error").hidden,false);
assert.equal($("export").disabled,true);
""".replace("EXPECTED", json.dumps("\t".join(map(str, rows[1])) + "\n"))
    result = subprocess.run(["node"], input=setup + source + assertions, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
