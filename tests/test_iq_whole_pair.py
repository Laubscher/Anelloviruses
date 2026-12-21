"""Synthetic paired whole-genus reports. No external tools, data or workflows."""

import csv
import json
from copy import deepcopy

import pytest

from scanellome_db import group_check as check
from scanellome_db.candidate_pages import sha256
from scanellome_db.visualization.dual_trees import candidate_record, companion
from scanellome_db.visualization.full_tree import whole_record
from test_group_check import GENUS, IQ_ALERT, IQ_CLEAR, example, mock_results


def pair(tmp_path, nt=IQ_ALERT, aa=IQ_CLEAR, extra=None):
    records, descriptor, _, _ = example()
    extra = extra or {}
    fasta = check.canonical_fasta({k: row[0] for k, row in records.items()} | extra)
    (tmp_path / "input.fa").write_bytes(fasta)
    mock_results(tmp_path, nt, aa)
    labels = {k: dict(group="ABCD"[int(tags["GROUP"]) - 1], species=tags["SPECIES"],
                      representative=k in descriptor["representatives"]) for k, (_, tags) in records.items()}
    raw = check.pair_from_work(tmp_path, GENUS, fasta, labels, extra)
    return records, descriptor, raw


def leaves(root):
    pending = [root]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            yield node


@pytest.mark.parametrize("nt,aa,label,sources", [
    (IQ_ALERT, IQ_CLEAR, "NT only", ["nt"]),
    (IQ_CLEAR, IQ_ALERT, "AA only", ["aa"]),
    (IQ_ALERT, IQ_ALERT.replace("83.5/94", "91.1/86"), "NT and AA", ["nt", "aa"]),
    (IQ_CLEAR, IQ_CLEAR, None, []),
])
def test_topologies_keep_independent_group_diagnostics(tmp_path, nt, aa, label, sources):
    records, descriptor, raw = pair(tmp_path, nt, aa)
    original = deepcopy(records)
    result = check.assess(GENUS, records, descriptor, raw)
    assert result["status"] == "assessed" and result["method"] == check.METHOD
    assert [row["topology"] for row in result["flags"]] == sources
    rows = list(csv.DictReader(check.table(result).decode().splitlines(), delimiter="\t"))
    assert {row["topology"] for row in rows} == {"nt", "aa"}
    assert {row["topology"] for row in rows if row["status"] == "no_flag"} == {"nt", "aa"} - set(sources)
    for row in result["flags"]:
        assert row["accessions"] == ["PX1", "PX2"]
        assert row["support"] is None
        expected = (91.1, 86) if row["topology"] == "aa" and len(sources) == 2 else (83.5, 94)
        assert (row["sh_alrt"], row["ufboot"]) == expected
        assert all((float(r["sh_alrt_pct"]), float(r["ufboot_pct"])) == expected
                   for r in rows if r["topology"] == row["topology"])
    full = whole_record(result, records, descriptor, "2026.1", "a" * 40)
    assert (full["newick"], full["aa_newick"], full["iqtree"]) == (nt, aa, raw["iqtree"])
    assert records == original
    attrs = {n["name"]: n["node_attrs"] for n in leaves(full["json"]["tree"])}
    assert attrs["PX1"]["group"]["value"] == "A"
    assert attrs["PX1"].get("group_review", {}).get("value") == label
    assert attrs["PX2"].get("group_review", {}).get("value") == label
    aa_view = companion(full)
    assert "AA (LG+F+G4)" in aa_view["description"]
    for node in leaves(aa_view["tree"]):
        assert node["node_attrs"].get("group_review") == attrs[node["name"]].get("group_review")


@pytest.mark.parametrize("bad", ["no_aa", "corrupt", "wrong_digest", "wrong_input", "different_tips",
                                 "single_support", "unsupported_model", "missing_manifest", "old_method"])
def test_partial_or_legacy_trees_cannot_pass_as_iq(tmp_path, bad):
    records, descriptor, raw = pair(tmp_path)
    if bad == "no_aa":
        del raw["aa_newick"]
    elif bad == "corrupt":
        raw["aa_newick"] = IQ_ALERT
    elif bad == "wrong_digest":
        raw["aa_tree_sha256"] = "0" * 64
    elif bad == "wrong_input":
        raw["iqtree"]["input_sha256"] = "0" * 64
    elif bad in ("different_tips", "single_support"):
        text = IQ_CLEAR.replace("BX1", "JX1") if bad == "different_tips" else IQ_CLEAR.replace("90/94", "0.914")
        raw["aa_newick"] = text
        raw["aa_tree_sha256"] = raw["iqtree"]["tree_sha256"]["aa"] = sha256(text.encode())
    elif bad == "unsupported_model":
        raw["iqtree"]["models"]["aa"] = "other"
    elif bad == "missing_manifest":
        del raw["iqtree"]
    else:
        raw["method"] = check.LEGACY_METHOD
    result = check.assess(GENUS, records, descriptor, raw)
    assert result["status"] == "unavailable" and result["flags"] == []
    assert "iqtree" not in result and "aa_newick" not in result


def test_no_support_invented_when_pruning_an_unassigned_leaf(tmp_path):
    extra = {"ZZ1": "X"}
    nt = IQ_ALERT.replace("PX1:1", "(PX1:1,ZZ1:1)97/100:1")
    aa = IQ_ALERT.replace("AX1:1", "(AX1:1,ZZ1:1)94/96:1")
    records, descriptor, raw = pair(tmp_path, nt, aa, extra)
    result = check.assess(GENUS, records, descriptor, raw, extra)
    assert result["status"] == "assessed" and result["no_hit_accessions"] == ["ZZ1"]
    assert [(row["topology"], row["sh_alrt"], row["ufboot"]) for row in result["flags"]] == [
        ("nt", None, None), ("aa", 83.5, 94)]
    assert not any("ZZ1" in row["accessions"] for row in result["flags"])
    whole = whole_record(result, records, descriptor, "2026.1", "a" * 40)
    assert whole["n"] == 11 and whole["r"] == 1
    assert "ZZ1" not in whole["proposed_metadata"]
    assert {tip["name"] for tip in leaves(whole["json"]["tree"])} == records.keys() | extra.keys()
    pending = next(tip for tip in leaves(companion(whole)["tree"]) if tip["name"] == "ZZ1")
    assert pending["node_attrs"]["review_status"]["value"] == "no_hit"


def prepared(tmp_path):
    info = {name: dict(species="s" + name, representative=name == "A", group="G") for name in "ABCD"}
    source = check.canonical_fasta(dict.fromkeys(info, "ATGGGCTAA"))
    (tmp_path / "input.fa").write_bytes(source)
    (tmp_path / "metadata.json").write_text(json.dumps(info))
    (tmp_path / "align.log").write_text("Strategy: FFT-NS-2\n")
    mock_results(tmp_path, "((A:1,B:1)92.5/98:0.1,C:1,D:1);", "((A:1,C:1)90/99:0.4,B:1,D:1);")
    manifest = json.loads((tmp_path / "iq.json").read_bytes())
    for key, label, seq in (("nt", "codons", "ATGGGC"), ("aa", "aa", "MG")):
        data = check.canonical_fasta(dict.fromkeys(info, seq))
        (tmp_path / f"aligned-{label}.fasta").write_bytes(data)
        manifest["alignment_sha256"][key] = sha256(data)
    (tmp_path / "iq.json").write_text(json.dumps(manifest))
    stats = dict(n=4, r=1, unique=1, sp=4, groups={"G": 4})
    report = dict(genus=GENUS, version="2026.1", alignment="protein-x", provenance={"revision": "a" * 40})
    return tmp_path, stats, report, "2026-12-20"


def test_candidate_support_and_tip_annotations_survive_a_topology_switch(tmp_path):
    record = candidate_record(*prepared(tmp_path))
    assert record["method"] == "FFT-NS-2" and record["aligner"] == "v7.505"
    assert "fasttree" not in record
    nt = record["json"]["tree"]
    attrs = next(node["node_attrs"] for node in leaves(nt) if node["name"] == "A")
    attrs.update(ictv={"value": "Exemplar"}, candidate_status={"value": "Published representative"})
    original = deepcopy(record)
    aa = companion(record)
    assert record == original
    assert aa["newick"] == record["aa_newick"] and "AA (LG+F+G4)" in aa["description"]
    aa_attrs = next(node["node_attrs"] for node in leaves(aa["tree"]) if node["name"] == "A")
    assert aa_attrs["div"] != attrs["div"]
    assert {k: v for k, v in aa_attrs.items() if k != "div"} == {k: v for k, v in attrs.items() if k != "div"}
    for tree, pair, support in ((nt, {"A", "B"}, (92.5, 98)), (aa["tree"], {"A", "C"}, (90, 99))):
        edge = next(c for c in tree["children"] if {n["name"] for n in leaves(c)} == pair)
        assert tuple(edge["node_attrs"][key]["value"] for key in ("sh_alrt", "ufboot")) == support


@pytest.mark.parametrize("bad", ["alignment", "mismatched_width", "duplicate", "invalid_base64", "input"])
def test_candidate_rejects_inconsistent_artifacts(tmp_path, bad):
    args = prepared(tmp_path)
    path = tmp_path / "aligned-aa.fasta"
    if bad == "invalid_base64":
        record = candidate_record(*args)
        record["fasta"]["aa"] = "unreadable!"
        with pytest.raises(ValueError, match="Unreadable"):
            companion(record)
        return
    if bad == "input":
        (tmp_path / "input.fa").write_text(">A\nATG\n")
    else:
        path.write_bytes(path.read_bytes().replace(b">D", b">A") if bad == "duplicate"
                         else path.read_bytes().replace(b"MG", b"MGG"))
        if bad != "alignment":
            manifest = json.loads((tmp_path / "iq.json").read_bytes())
            manifest["alignment_sha256"]["aa"] = sha256(path.read_bytes())
            (tmp_path / "iq.json").write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        candidate_record(*args)
