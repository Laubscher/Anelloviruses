import csv
import hashlib
import json
import re

from scanellome_db import group_check as check
from scanellome_db.candidate_pages import encoded, sha256, tree_inputs
from scanellome_db.visualization import candidate
from test_candidate_pages import GENUS, apply_plan, make_plan, pages, payload, snapshot_bundle, snapshot_tree

TREE = "((AX1,AX2),((BX1,(PX1,PX2)0.998),BX2),(CX1,CX2),(DX1,DX2));"


IQ_ALERT = ("((AX1:1,AX2:1)80/95:1,((BX1:1,(PX1:1,PX2:1)83.5/94:1)95/93:1,BX2:1)96/99:1,"
            "(CX1:1,CX2:1)91/95:1,(DX1:1,DX2:1)92/96:1);")
IQ_CLEAR = ("(((AX1:1,AX2:1)90/94:1,(PX1:1,PX2:1)91/92:1)90/99:1,(BX1:1,BX2:1)95/98:1,"
            "(CX1:1,CX2:1)91/95:1,(DX1:1,DX2:1)92/96:1);")


def mock_results(folder, nt=IQ_ALERT, aa=IQ_CLEAR):
    manifest = dict(version="2.3.6", models={"nt": "GTR+F+G4", "aa": "LG+F+G4"},
                    seed=20261219, ufboot=1000, sh_alrt=1000, mafft="v7.505", translation="protein-x",
                    input_sha256=sha256((folder / "input.fa").read_bytes()),
                    alignment_sha256={"nt": "d" * 64, "aa": "e" * 64},
                    tree_sha256={"nt": sha256(nt.encode()), "aa": sha256(aa.encode())})
    (folder / "tree.nwk").write_text(nt + "\n")
    (folder / "tree-aa.nwk").write_text(aa + "\n")
    (folder / "iq.json").write_text(json.dumps(manifest))


def mock_fasttree(folder, nt=IQ_ALERT, aa=IQ_CLEAR):
    def single(text):
        return re.sub(r"[0-9.]+/[0-9.]+", "0.998", text)
    mock_results(folder, single(nt), single(aa))
    path = folder / "iq.json"
    manifest = json.loads(path.read_bytes())
    for key in ("seed", "sh_alrt", "ufboot"):
        del manifest[key]
    manifest.update(engine="FastTree", version="2.1.11", models={"nt": "GTR+CAT", "aa": "LG+CAT"})
    path.write_text(json.dumps(manifest))


def example():
    records = {}
    for group, label in zip("ABCDP", ("1", "2", "3", "4", "1")):
        for i in (1, 2):
            records[group + "X" + str(i)] = ("X", dict(GROUP=label, SPECIES=group))
    descriptor = {"representatives": ["PX1"]}
    fasta = check.canonical_fasta({key: row[0] for key, row in records.items()})
    raw = dict(input_sha256=check.fingerprint(GENUS, fasta), newick=TREE,
               tree_sha256=hashlib.sha256(TREE.encode()).hexdigest())
    return records, descriptor, raw, fasta


def test_alert_and_escaping():
    records, descriptor, raw, _ = example()
    result = check.assess(GENUS, records, descriptor, raw)
    assert result["status"] == "assessed" and result["method"] == check.LEGACY_METHOD
    assert "iqtree" not in result and "aa_newick" not in result
    assert result["flags"] == [dict(species="P", group="A", neighbour="B", surrounding=2,
                                    accessions=["PX1", "PX2"], representatives=["PX1"], support=0.998)]
    assert b"PX1\tP\tA\tB\tyes\t0.998" in check.table(result)
    assert "Review P" not in check.notice(result)
    for key in ("PX1", "PX2"):
        records[key][1]["SPECIES"] = "=<img>"
    result = check.assess(GENUS, records, descriptor, raw)
    assert "<img>" not in check.notice(result)
    assert b"'=<img>" in check.table(result)


def test_missing_malformed_and_stale_results_are_never_a_pass():
    records, descriptor, raw, _ = example()
    for newick in ("(((;", TREE.replace("PX1", "PX2"), TREE.replace("CX2", "UNKNOWN"), "();", "(x,y);"):
        bad = dict(raw, newick=newick, tree_sha256=hashlib.sha256(newick.encode()).hexdigest())
        assert check.assess(GENUS, records, descriptor, bad)["status"] == "unavailable"
    assert check.assess(GENUS, records, descriptor, {})["status"] == "unavailable"
    assert check.assess(GENUS, records, descriptor, dict(raw, tree_sha256="0"*64))["status"] == "unavailable"
    records["PX1"][1]["GENOTYPE"] = "new"
    assert check.assess(GENUS, records, descriptor, raw)["flags"]
    records["PX1"] = ("Y", records["PX1"][1])
    assert check.assess(GENUS, records, descriptor, raw)["status"] == "unavailable"


def test_two_groups_and_editor_survive_an_unavailable_check(pages):
    bundle = snapshot_bundle()
    supplied = {"groups": {"A": snapshot_tree(bundle, "A")}, "group_review": {"newick": "bad"}}
    files = make_plan(pages, bundle, supplied)
    info = json.loads(files["candidates/alphatorquevirus/group_review.json"])
    assert info["status"] == "insufficient_groups" and info["flags"] == []
    assert b"not assessed" in files["candidates/alphatorquevirus.html"]
    assert b'group_review.tsv' in files["candidates/alphatorquevirus.html"]
    assert b'group_review.json' in files["candidates/alphatorquevirus.html"]
    assert b"annotationSave" in files["candidates/alphatorquevirus-a.html"]
    assert b'id="curationDialog"' in files["candidates/alphatorquevirus-a.html"]
    assert files["candidates/alphatorquevirus/review.tsv"] == bundle["files"]["review.tsv"]


def test_cache_reuse_does_not_run_alignment(monkeypatch):
    from scanellome_db.visualization import fast_pair

    records, descriptor, raw, fasta = example()
    tags = {key: dict(group="ABCD"["1234".index(row[1]["GROUP"])], species=row[1]["SPECIES"],
                      representative=key in descriptor["representatives"]) for key,row in records.items()}
    report = {"ready": True, "groups": {"A":4, "B":2, "C":2, "D":2}, "scope": "candidate_sequences"}
    monkeypatch.setattr(candidate, "_inspect", lambda *a, **kw: (report, (fasta, tags, {}, {})))
    calls = []
    def run(folder, threads, translation):
        assert (folder / "input.fa").read_bytes() == fasta
        mock_fasttree(folder)
        calls.append(translation)
    monkeypatch.setattr(fast_pair, "infer_pair", run)
    # The pre-existing single FastTree result must not be reused as a pair.
    pair = check.compute(None, None, GENUS, raw, 2)
    assert pair["method"] == check.FASTTREE_METHOD
    assert pair["newick"] != pair["aa_newick"]
    assert check.compute(None, None, GENUS, pair, 2) == pair
    assert calls == ["protein-x"]


def test_fasttree_alerts_and_exports_use_local_support_per_topology(tmp_path):
    records, descriptor, _, fasta = example()
    tags = {key: dict(group="ABCD"[int(row[1]["GROUP"]) - 1], species=row[1]["SPECIES"],
                      representative=key in descriptor["representatives"]) for key, row in records.items()}
    (tmp_path / "input.fa").write_bytes(fasta)
    mock_fasttree(tmp_path)
    raw = check.pair_from_work(tmp_path, GENUS, fasta, tags, {})
    report = check.assess(GENUS, records, descriptor, raw)
    assert report["status"] == "assessed" and report["method"] == check.FASTTREE_METHOD
    flag, = report["flags"]
    assert flag["topology"] == "nt" and flag["sh_like"] == 0.998
    assert "sh_alrt" not in flag and "ufboot" not in flag
    rows = list(csv.DictReader(check.table(report).decode().splitlines(), delimiter="\t"))
    assert [(row["topology"], row["sh_like"]) for row in rows] == [
        ("nt", "0.998"), ("nt", "0.998"), ("aa", "")]
    assert "FastTree" in check.notice(report) and "IQ-TREE" not in check.notice(report)
    raw["method"] = check.METHOD
    assert check.assess(GENUS, records, descriptor, raw)["status"] == "unavailable"


def test_optional_coloring_preserves_standard_editor_and_navigation(pages, monkeypatch):
    bundle = snapshot_bundle()
    current = snapshot_tree(bundle, "A")
    alert = dict(species="example_taxon", accessions=["XY100001"], representatives=["XY100001"],
                 group="A", neighbour="F", support=None, surrounding=5)
    def assess(*args):
        return dict(status="assessed", sequences=8, flags=[alert], genus=GENUS)
    monkeypatch.setattr(check, "assess", assess)
    files = make_plan(pages, bundle, {"groups": {"A": current, "B": snapshot_tree(bundle, "B")}})
    assert b"example_taxon" not in files["candidates/alphatorquevirus.html"]
    first = payload(files["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    second = payload(files["candidates/alphatorquevirus-b.html"])["sets"][GENUS.lower()]
    assert b"annotationSave" in files["candidates/alphatorquevirus-a.html"]
    assert b'id="curationDialog"' in files["candidates/alphatorquevirus-a.html"]
    assert "group_review" in first["json"]["meta"]["filters"]
    assert "group_review" not in second["json"]["meta"]["filters"]
    assert not first["candidate_publication"].get("group_check")
    assert files["candidates/alphatorquevirus/group_review.tsv"].count(b"XY100001") == 1


def three_groups():
    bundle = snapshot_bundle(reps=(1, 3, 4))
    files, state = bundle["files"], bundle["state"]
    for name in ("representatives.fasta", "all_sequences.fasta"):
        files[name] = b">".join(
            part.replace(b"GROUP=2", b"GROUP=3") if part.startswith(b"XY100004,") else part
            for part in files[name].split(b">")
        )
    members = json.loads(files["members.json"])
    members["XY100004"]["representative"] = "XY100004"
    files["members.json"] = encoded(members)
    descriptor = json.loads(files["tree_snapshot.json"])
    descriptor.update(groups={"A": 2, "B": 1, "C": 1}, sha256=sha256(files["all_sequences.fasta"]))
    files["tree_snapshot.json"] = encoded(descriptor)
    state.update(all_sequences_sha256=descriptor["sha256"], members_sha256=sha256(files["members.json"]),
                 representatives_sha256=sha256(files["representatives.fasta"]),
                 tree_snapshot_sha256=sha256(files["tree_snapshot.json"]))
    files["state.json"] = encoded(state)
    bundle["state_sha256"] = sha256(files["state.json"])
    records, _ = tree_inputs(GENUS, bundle)
    fasta = check.canonical_fasta({key: row[0] for key, row in records.items()})
    tree = "((XY100001:0.1,XY100002:0.2)0.98:0.1,XY100003:0.2,XY100004:0.3);"
    raw = dict(input_sha256=check.fingerprint(GENUS, fasta), newick=tree, tree_sha256=sha256(tree.encode()))
    return bundle, {"groups": {"A": snapshot_tree(bundle, "A")}, "group_review": raw}


def test_full_tree_preserves_context_and_expires_on_mismatched_input(pages):
    bundle, data = three_groups()
    result = make_plan(pages, bundle, data)
    assert b'href="alphatorquevirus-whole.html">Open full tree' in result["candidates/alphatorquevirus.html"]
    group = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    whole = payload(result["candidates/alphatorquevirus-whole.html"])["sets"][GENUS.lower()]
    assert group["candidate_publication"]["whole_tree"] is True
    assert whole["candidate_publication"]["state_sha256"] == bundle["state_sha256"]
    assert whole["candidate_publication"]["groups"] == group["candidate_publication"]["groups"]
    assert whole["curation_context"] == group["curation_context"]
    assert set(whole["annotation_context"]["clusters"]) == {"XY100001", "XY100003", "XY100004"}
    assert set(group["annotation_context"]["clusters"]) == {"XY100001"}
    assert whole["newick"].strip() == data["group_review"]["newick"]
    assert (whole["n"], whole["r"]) == (4, 3)
    assert not whole.get("fasta")
    apply_plan(pages, result)
    data["group_review"]["input_sha256"] = "0" * 64
    updated = make_plan(pages, bundle, data)
    assert b"Open full tree" not in updated["candidates/alphatorquevirus.html"]
    assert b"Full tree unavailable" in updated["candidates/alphatorquevirus-whole.html"]
    group = payload(updated["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert "whole_tree" not in group["candidate_publication"]


def test_render_failure_preserves_group_trees_and_report(pages, monkeypatch):
    from scanellome_db import candidate_pages
    original = candidate_pages.render_preview

    def fail_whole(tree, **options):
        if not tree["preview"].get("group"):
            raise ValueError("No whole-genus preview")
        return original(tree, **options)

    monkeypatch.setattr(candidate_pages, "render_preview", fail_whole)
    bundle, data = three_groups()
    result = make_plan(pages, bundle, data)
    assert b"Open full tree" not in result["candidates/alphatorquevirus.html"]
    assert b"Full tree unavailable" in result["candidates/alphatorquevirus-whole.html"]
    group = payload(result["candidates/alphatorquevirus-a.html"])["sets"][GENUS.lower()]
    assert "whole_tree" not in group["candidate_publication"]
    review = json.loads(result["candidates/alphatorquevirus/group_review.json"])
    assert review["status"] == "assessed" and review["newick"] == data["group_review"]["newick"]

def test_coloring_is_optional_for_multiple_species_and_clears_stale_cache():
    from scanellome_db.visualization.full_tree import review_coloring
    tips = [dict(name=key, node_attrs={"group": {"value": "Q"}}) for key in ("XA1", "XB2", "XC3")]
    data = dict(meta=dict(display_defaults={"color_by": "group"}), tree=dict(node_attrs={}, children=tips))
    for _ in range(2):
        review_coloring(data, dict(status="assessed", flags=[dict(accessions=["XA1"]), dict(accessions=["XC3"])]))
        assert data["meta"]["filters"] == ["group_review"]
        assert data["meta"]["display_defaults"] == {"color_by": "group"}
        assert [t["node_attrs"]["group_review"]["value"] for t in tips] == ["Flagged", "Other tips", "Flagged"]
    review_coloring(data, dict(status="unavailable"))
    assert not data["meta"]["filters"] and not data["meta"]["colorings"]
    assert all(t["node_attrs"] == {"group": {"value": "Q"}} for t in tips)
