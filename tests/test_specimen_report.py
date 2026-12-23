import csv
from io import StringIO

import pytest

from scanellome_db.specimen_report import report_files


def _tip(version, ids="", **fields):
    attrs = dict(specimen_version=version, specimen_ref_ids=ids, **fields)
    return {"name": version.partition(".")[0], "node_attrs": {k: {"value": v} for k, v in attrs.items()}}


def _tree(*tips, **citations):
    return {"json": {"tree": {"children": list(tips)}, "specimen_references": citations}}


def _rows(data):
    return list(csv.DictReader(StringIO(data.decode()), delimiter="\t"))


def test_specimen_report_joins_deduplicated_references_across_groups_and_versions():
    article = dict(kind="publication", doi="10.1234/TEST", authors=["F. First", "G. Next"],
                   pubmed="12345", journal="Journal", title="Article", consortium="Study team")
    submit = dict(kind="submission", authors=["H. Other"], journal="Submitted to private address",
                  submission_date="2011-04-02")
    group = _tree(_tip("XY001.1", "aa bb", sample_type="Plasma", host="Host"), aa=article, bb=submit)
    whole = _tree(_tip("XY001.1", "aa", sample_type="Plasma"),
                  _tip("XY001.2", "aa"), _tip("XY002.1", "cc"),
                  aa=article, cc=dict(kind="study", doi="10.1234/test"),
                  dd=dict(kind="publication", title="Undisplayed"))
    files = report_files(iter([group, whole, group]), "candidates")
    assert report_files([whole, group], "candidates") == files
    assert set(files) == {"candidates/" + n for n in ("references.html", "metadata.tsv", "references.tsv")}
    meta = _rows(files["candidates/metadata.tsv"])
    assert [m["accession_version"] for m in meta] == ["XY001.1", "XY001.2", "XY002.1"]
    assert meta[0]["sample_type"] == "Plasma" and meta[0]["reference_ids"] == "aa bb"
    assert meta[2]["reference_ids"] == "aa"
    citation, submission = _rows(files["candidates/references.tsv"])
    assert citation["accession_count"] == "2" and citation["source"] == "GenBank | SCANellome"
    assert citation["authors"] == "F. First | G. Next"
    assert submission["authors"] == "H. Other" and submission["journal"] == ""
    assert submission["submission_date"] == "2011-04-02"
    page = files["candidates/references.html"].decode()
    assert "GenBank submitters" in page and "Study team" in page
    assert "Undisplayed" not in page and "private address" not in page
    assert "https://doi.org/10.1234/TEST" in page and "https://pubmed.ncbi.nlm.nih.gov/12345/" in page
    assert "https://www.ncbi.nlm.nih.gov/nuccore/XY001.1" in page


def test_specimen_report_safe_public_links_and_export():
    record = _tree(_tip("AB001.2", "ab", isolate=" \t=1+1", isolation_source="\n+value\ttext"),
                   ab=dict(kind="study", title="<script>bad</script>", doi="javascript:bad",
                           authors=["@value"], consortium="-test"))
    files = report_files([record], "phylogeny")
    meta, = _rows(files["phylogeny/metadata.tsv"])
    assert meta["isolate"] == "'=1+1" and meta["isolation_source"] == "'+value text"
    ref, = _rows(files["phylogeny/references.tsv"])
    assert ref["authors"] == "'@value" and ref["consortium"] == "'-test" and not ref["doi"]
    page = files["phylogeny/references.html"].decode()
    assert 'href="../candidates/index.html"' in page and 'href="metadata.tsv"' in page
    assert "&lt;script&gt;bad" in page and "<script>" not in page and "javascript:" not in page


def test_specimen_report_missing_and_unverified_metadata():
    assert report_files([], "phylogeny") == {}
    wrong = _tip("XY005.1")
    wrong["name"] = "XY004.1"
    assert report_files([_tree(wrong, {"name": "XY007", "node_attrs": {}})], "candidates") == {}
    files = report_files([_tree(_tip("XY001.1", sample_type="Blood"))], "phylogeny")
    assert not _rows(files["phylogeny/references.tsv"])
    assert _rows(files["phylogeny/metadata.tsv"])[0]["sample_type"] == "Blood"
    with pytest.raises(ValueError):
        report_files([], "../")


def test_specimen_report_carries_joint_credit_for_a_curated_genbank_link():
    record = _tree(_tip("AB101.1", "abc"), abc=dict(kind="publication", curated=True, doi="10.1234/link"))
    record["name"] = "Unclassified"
    files = report_files([record], "candidates")
    assert _rows(files["candidates/references.tsv"])[0]["source"] == "GenBank | SCANellome"
    assert _rows(files["candidates/metadata.tsv"])[0]["tree_genus"] == "Unclassified"
