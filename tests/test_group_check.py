import hashlib
import json

from scanellome_db import group_check as check

from scanellome_db.visualization import candidate, trees
from test_candidate_pages import GENUS, make_plan, pages, snapshot_bundle, snapshot_tree

TREE = "((AX1,AX2),((BX1,(PX1,PX2)0.998),BX2),(CX1,CX2),(DX1,DX2));"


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
    assert result["status"] == "assessed"
    assert result["flags"] == [dict(species="P", group="A", neighbour="B", surrounding=2,
                                    accessions=["PX1", "PX2"], representatives=["PX1"], support=0.998)]
    assert b"PX1\tP\tA\tB\tyes\t0.998" in check.table(result)
    assert "Review P" in check.notice(result)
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
    records, descriptor, raw, fasta = example()
    tags = {key: dict(group="ABCD"["1234".index(row[1]["GROUP"])], species=row[1]["SPECIES"],
                      representative=key in descriptor["representatives"]) for key,row in records.items()}
    report = {"ready": True, "groups": {"A":4, "B":2, "C":2, "D":2}, "scope": "candidate_sequences"}
    monkeypatch.setattr(candidate, "_inspect", lambda *a, **kw: (report, (fasta, tags, {}, {})))
    calls = []
    def run(folder, threads, translation):
        assert (folder / "input.fa").read_bytes() == fasta
        (folder / "tree.nwk").write_text(TREE)
        calls.append(translation)
    monkeypatch.setattr(trees, "run_tree", run)
    assert check.compute(None, None, GENUS, {}, 2) == raw
    assert check.compute(None, None, GENUS, raw, 2) == raw
    assert calls == ["protein-x"]


def test_warning_keeps_editor_and_scopes_alerts_per_group(pages, monkeypatch):
    bundle = snapshot_bundle()
    current = snapshot_tree(bundle, "A")
    alert = dict(species="homin35", accessions=["XY100001"], representatives=["XY100001"],
                 group="A", neighbour="F", support=None, surrounding=5)
    def assess(*args):
        return dict(status="assessed", sequences=8, flags=[alert], genus=GENUS)
    monkeypatch.setattr(check, "assess", assess)
    files = make_plan(pages, bundle, {"groups": {"A": current, "B": snapshot_tree(bundle, "B")}})
    assert b"Review homin35" in files["candidates/alphatorquevirus.html"]
    assert b"Cross-group review" in files["candidates/alphatorquevirus-a.html"]
    assert b"annotationSave" in files["candidates/alphatorquevirus-a.html"]
    assert b'id="curationDialog"' in files["candidates/alphatorquevirus-a.html"]
    assert b"Cross-group review" not in files["candidates/alphatorquevirus-b.html"]
    assert files["candidates/alphatorquevirus/group_review.tsv"].count(b"XY100001") == 1
