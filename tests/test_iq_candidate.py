import json
from pathlib import Path

import pytest
import yaml

from scanellome_db import iq_candidate as iq
from scanellome_db import candidate_pages, iq_links


GENUS = "Alphatorquevirus"
NEWICK = "((A:1,B:1)92.5/98:0.1,C:1,D:1);"
PREFIX = "candidates/iqtree/alphatorquevirus/"


@pytest.fixture
def snap():
    rows = {n: ("ATGGCTTAA", {"GROUP": "3c" if n in "AB" else "3a", "SPECIES": "sp" + n})
            for n in "ABCDE"}
    return iq.Snapshot(GENUS, "a" * 64, dict(target_version="2026.2", generation=2,
                       all_sequences_sha256="f" * 64), rows, set("ABCD"))


def result(snap, scope="representatives", molecule="nt", tree=NEWICK):
    meta = snap.provenance(scope, molecule)
    return dict(**meta, newick=tree, tree_sha256=iq.sha(tree.encode()), alignment_sha256="b" * 64,
                settings=dict(method="mafft-auto-protein-x-v1", mafft="v7.505",
                              iqtree="IQ-TREE multicore version 2.0.7",
                              argv=iq.arguments(molecule, 4, iq.SEED),
                              input_sha256=meta["input_sha256"]))


def test_separate_inputs_and_group_diagnosis(snap):
    assert b">E" in snap.input("all") and b">E" not in snap.input("representatives")
    assert b"3c" not in snap.input("representatives")
    data = iq.dataset(snap, result(snap))
    group = next(x for x in data["groups"] if x["group"] == "F")
    assert group["tips"] == 2 and group["monophyletic"] is True
    assert (group["sh_alrt"], group["ufboot"]) == (92.5, 98)
    conflict = iq.dataset(snap, result(snap, tree="((A:1,C:1)91/99:0.4,B:1,D:1);"))
    assert all(r["monophyletic"] is False for r in conflict["groups"])
    del snap.state["all_sequences_sha256"]
    with pytest.raises(ValueError, match="Legacy"):
        snap.input("all")


@pytest.mark.parametrize("field", ["state_sha256", "input_sha256", "model", "tree_sha256", "alignment_sha256"])
def test_reject_inconsistent_results(snap, field):
    row = result(snap)
    row[field] = "bad"
    with pytest.raises(ValueError):
        iq.dataset(snap, row)


def test_require_full_search_and_correct_tips(snap):
    row = result(snap)
    row["settings"]["argv"].extend(["-g", "fixed"])
    with pytest.raises(ValueError):
        iq.dataset(snap, row)
    for tree in (NEWICK.replace("92.5/98", ""), NEWICK.replace("D:1", "E:1")):
        with pytest.raises(ValueError):
            iq.dataset(snap, result(snap, tree=tree))


def test_merge_different_jobs_for_same_snapshot_only(tmp_path, snap):
    base = tmp_path / "candidates"
    base.mkdir()
    catalog = dict(schema=candidate_pages.SCHEMA, genera={GENUS: dict(
        generation=2, representatives=4, sequences=5, tree_status="current",
        state_sha256=snap.digest, all_sequences_sha256="f" * 64)})
    (base / "catalog.json").write_bytes(iq.encoded(catalog))
    (base / "alphatorquevirus.html").write_text('<section class="notice" id="group-check"></section>')
    full = "((A:1,C:1)89/99:0.4,(B:1,D:1)75/90:0.2,E:1);"
    for counter, row in enumerate([result(snap), result(snap, "all", "nt", full),
                                   result(snap, molecule="aa"), result(snap, "all", "aa", full)], 1):
        files = iq.plan(tmp_path, snap, row)
        assert len(json.loads(files[PREFIX+"results.json"])["results"]) == counter
        assert b"@@PAYLOAD@@" not in files[PREFIX+"index.html"]
        for name, body in files.items():
            (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / name).write_bytes(body)
    for name in ("index.html", "alphatorquevirus.html"):
        assert (base / name).read_text().count(iq_links.iq_link(GENUS)) == 1
    def refresh():
        planned = {"candidates/catalog.json": iq.encoded(catalog),
                   "candidates/index.html": candidate_pages.render_catalog(catalog["genera"], pages=tmp_path).encode(),
                   "candidates/alphatorquevirus.html": (base / "alphatorquevirus.html").read_bytes()}
        iq_links.attach(tmp_path, planned)
        assert (iq_links.iq_link(GENUS).encode() in planned["candidates/index.html"]) == (
            iq_links.iq_link(GENUS).encode() in planned["candidates/alphatorquevirus.html"])
        return planned["candidates/index.html"].decode()
    assert iq_links.iq_link(GENUS) in refresh()
    snap.digest = "c" * 64
    with pytest.raises(ValueError, match="matching candidate"):
        iq.plan(tmp_path, snap, result(snap))
    catalog["genera"][GENUS]["state_sha256"] = snap.digest
    (base / "catalog.json").write_bytes(iq.encoded(catalog))
    assert iq_links.iq_link(GENUS) not in refresh()
    later = iq.plan(tmp_path, snap, result(snap))
    assert len(json.loads(later[PREFIX+"results.json"])["results"]) == 1


def test_no_publishable_output_on_deadline(tmp_path, snap, monkeypatch):
    out = tmp_path / "status"
    monkeypatch.setenv("GITHUB_OUTPUT", str(out))
    monkeypatch.setattr(iq.Snapshot, "read", lambda *a: snap)
    monkeypatch.setattr(iq, "infer", lambda *a, **k: False)
    iq.main(["run", "--work", str(tmp_path), "--genus", "alpha", "--scope", "all", "--molecule", "nt"])
    assert out.read_text().splitlines() == ["complete=false", "snapshot=" + snap.digest]
    assert not (tmp_path / snap.digest / "all-nt.json").exists()
    assert not (tmp_path / snap.digest / "index.html").exists()


def test_independent_dispatch_and_shared_job():
    base = Path(__file__).parents[1] / ".github" / "workflows"

    def read(name):
        return yaml.load((base / f"iqtree-{name}.yml").read_text(), Loader=yaml.BaseLoader)

    for scope in iq.SCOPES:
        workflow = read(scope)
        assert list(workflow["on"]) == ["workflow_dispatch"]
        tree = workflow["jobs"]["tree"]
        assert tree["with"]["scope"] == scope and tree["with"]["molecule"] == "${{ matrix.molecule }}"
        assert tree["uses"] == "./.github/workflows/iqtree-job.yml"
        assert tree["strategy"]["fail-fast"] == "false"
    jobs = read("job")["jobs"]
    calc = jobs["compute"]
    assert calc["permissions"] == {"contents": "read"} and calc["timeout-minutes"] == "360"
    assert "complete == 'true'" in jobs["publish"]["if"]
    assert "inputs.publish" in jobs["publish"]["if"]
    assert jobs["publish"]["concurrency"]["group"] == "publication-db-anellovirus"
