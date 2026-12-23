"""Targeted IQ-TREE artifacts are bound to one request, snapshot and tip set."""

from copy import deepcopy
import json
from pathlib import Path
import re
import subprocess

import pytest
import yaml

from scanellome_db import target_iq as target
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.visualization.protein import translate_preview
from test_candidate_pages import GENUS, payload, snapshot_bundle
from test_no_hit_tree import ACC, fixture as with_pending


REQUEST_ID = "c758091f-553e-46d1-8bbc-fafeab71683a"
PATH = f".github/requests/target-iq/{GENUS}/{REQUEST_ID}.json"


def request_for(bundle):
    return dict(schema=target.SCHEMA, genus=GENUS, expected_state_sha256=bundle["state_sha256"],
                generation=bundle["state"]["generation"], target_version=bundle["state"]["target_version"],
                request_id=REQUEST_ID, accessions=[f"XY10000{i}" for i in (1, 2, 3, 4)],
                reason="Review this split")


def push(repo, tmp_path, change=None):
    def git(*args):
        return target.git(repo.root, *args).decode().strip()

    git("init", "-q")
    git("config", "user.name", "Test")
    git("config", "user.email", "test@example.invalid")
    git("add", ".")
    git("commit", "-qm", "Baseline")
    before = git("rev-parse", "HEAD")
    path = repo.root / PATH
    path.parent.mkdir(parents=True)
    path.write_text(json.dumps(request_for(snapshot_bundle())))
    if change:
        change(path)
    git("add", ".")
    git("commit", "-qm", "Request")
    head = git("rev-parse", "HEAD")
    event = tmp_path / "push.json"
    event.write_text(json.dumps(dict(before=before, after=head)))
    return dict(GITHUB_EVENT_NAME="push", GITHUB_REF="refs/heads/dev", GITHUB_EVENT_PATH=str(event),
                GITHUB_REPOSITORY="Laubscher/Anelloviruses", GITHUB_SHA=head)


def test_exact_request_at_push(repo, tmp_path):
    event = push(repo, tmp_path)
    assert target.read_push(repo, event) == request_for(snapshot_bundle())
    with pytest.raises(ValueError, match="dev commit"):
        target.read_push(repo, dict(event, GITHUB_REF="refs/heads/main"))


@pytest.mark.parametrize("change", [
    lambda p: p.with_name("extra.json").write_text("{}"),
    lambda p: p.rename(p.with_name("unsafe.json")),
    lambda p: p.chmod(0o755),
    lambda p: p.write_text('{"generation": 7,' + p.read_text()[1:]),
    lambda p: p.write_text(p.read_text().replace(GENUS, "Betatorquevirus")),
])
def test_unbound_or_mixed_push_rejected(repo, tmp_path, change):
    event = push(repo, tmp_path, change)
    with pytest.raises(ValueError):
        target.read_push(repo, event)


@pytest.mark.parametrize("override", [
    {"generation": 2}, {"generation": True}, {"expected_state_sha256": "a" * 64},
    {"target_version": "2025.1"}, {"accessions": ["XY100001"] * 4}, {"accessions": ["A", "B", "C"]},
    {"accessions": ["XY100001", "XY100002", "XY100003", "OFFSITE"]},
    {"accessions": [f"A{i}" for i in range(201)]}, {"reason": ""}, {"reason": "test\x00"},
    {"reason": "a" * 501}, {"reason": "  "}, {"fasta": ">E\nATG\n"},
])
def test_invalid_or_stale_selection(repo, monkeypatch, override):
    bundle = snapshot_bundle()
    monkeypatch.setattr(target, "load_candidate", lambda *a: bundle)
    with pytest.raises(ValueError):
        target.selection(repo, request_for(bundle) | override)


def test_pending_review_membership_is_current_and_read_only(repo, monkeypatch):
    bundle, _ = with_pending()
    original = deepcopy(bundle)
    monkeypatch.setattr(target, "load_candidate", lambda *a: bundle)
    req = request_for(bundle)
    req["accessions"][-1] = ACC
    fasta, info, _ = target.selection(repo, req)
    assert info[ACC]["review_status"] == "no_hit" and not info[ACC]["representative"]
    assert b">XY100004" not in fasta and fasta.count(b">") == 4
    assert bundle == original
    bundle["tree_ignored"] = {ACC}
    with pytest.raises(ValueError, match="ineligible"):
        target.selection(repo, req)


def infer(folder, threads, *, translation):
    assert translation == "protein-x"
    rows = [(name, translate_preview(seq, name)) for name, seq in read_fasta(folder / "input.fa")]
    (folder / "align.log").write_text("Strategy: L-INS-i")
    a, b, c, d = (k for k, _ in rows)
    meta = dict(version="2.0.7", models=target.dual_inference.MODELS, seed=20261219,
                sh_alrt=1000, ufboot=1000, mafft="v7.525", translation=translation,
                input_sha256=target.sha((folder / "input.fa").read_bytes()), alignment_sha256={}, tree_sha256={})
    for k, i in (("aa", 0), ("nt", 1)):
        path = folder / target.dual_inference.ALIGNMENTS[k]
        write_fasta(path, [(key, seq[i]) for key, seq in rows])
        meta["alignment_sha256"][k] = target.sha(path.read_bytes())
        tree = f"(({a}:1,{b}:1)95/98:0.1,{c}:1,{d}:1);".encode()
        (folder / target.dual_inference.TREES[k]).write_bytes(tree)
        meta["tree_sha256"][k] = target.sha(tree)
        b, c = c, b
    (folder / "iq.json").write_text(json.dumps(meta))
    return meta


def test_offline_viewer_and_manifest(repo, tmp_path, monkeypatch):
    bundle = snapshot_bundle()
    original = deepcopy(bundle)
    monkeypatch.setattr(target, "load_candidate", lambda *a: bundle)
    monkeypatch.setattr(target.dual_inference, "infer_pair", infer)
    req = request_for(bundle)
    req["reason"] = "Check </script> before applying"
    out = tmp_path / "result"
    target.build(repo, req, out)
    assert original == bundle
    manifest = json.loads((out / "manifest.json").read_bytes())
    assert req == manifest["request"]
    assert {"tree.nwk", "tree-aa.nwk", "aligned-aa.fasta", "aligned-codons.fasta",
            "input.fa", "metadata.json", "index.html", "viewer-source.zip"} <= manifest["files"].keys()
    for name, checksum in manifest["files"].items():
        assert target.sha((out / name).read_bytes()) == checksum
    page = (out / "index.html").read_bytes()
    assert req["reason"].encode() not in page and b'id="iq-aa">' in page
    record = payload(page)["sets"][GENUS.lower()]
    assert record["preview"]["targeted"] and record["preview"]["generation"] == req["generation"]
    assert "annotation_context" not in record and "curation_context" not in record
    assert record["aa_newick"] != record["newick"]
    assert record["n"] == 4 and record["r"] == 2


def test_offline_review_keeps_pending_tip_out_of_species_counts(repo, tmp_path, monkeypatch):
    bundle, _ = with_pending()
    monkeypatch.setattr(target, "load_candidate", lambda *a: bundle)
    monkeypatch.setattr(target.dual_inference, "infer_pair", infer)
    req = request_for(bundle)
    req["accessions"][-1] = ACC
    out = tmp_path / "review"
    target.build(repo, req, out)
    record = payload((out / "index.html").read_bytes())["sets"][GENUS.lower()]
    assert record["preview"]["no_hit_accessions"] == [ACC] and record["n"] == 4
    assert "Unassigned" not in record["species"] and sum(record["species"].values()) == 3
    assert ACC in record["newick"] and ACC in record["aa_newick"]
    for scale in record["json"]["meta"]["colorings"]:
        if scale["key"] in {"species", "group"}:
            assert dict(scale["scale"])["Unassigned"] == "#d60078"


def test_no_artifact_on_pause(repo, tmp_path, monkeypatch):
    monkeypatch.setattr(target, "load_candidate", lambda *a: snapshot_bundle())
    monkeypatch.setattr(target, "read_push", lambda *a: request_for(snapshot_bundle()))
    monkeypatch.chdir(repo.root)
    monkeypatch.setenv("SCANELLOME_IQ_DEADLINE", "1")
    out = tmp_path / "result"
    assert target.main(["--out", str(out)]) == 75
    assert not out.exists()


def test_workflow_is_read_only_and_uploads_only_on_success():
    doc = yaml.load((Path(__file__).parents[1] / ".github/workflows/target-iq.yml").read_text(),
                    Loader=yaml.BaseLoader)
    assert doc["on"] == {"push": {"branches": ["dev"], "paths": [".github/requests/target-iq/*/*.json"]}}
    assert doc["permissions"] == {"contents": "read"}
    job = doc["jobs"]["review"]
    assert "permissions" not in job and "refs/heads/dev" in job["if"]
    assert job["steps"][0]["with"]["persist-credentials"] == "false"
    for step in job["steps"]:
        if "run" in step:
            assert "${{" not in step["run"]
            subprocess.run(["bash", "-n"], input=step["run"], text=True, check=True)
        else:
            assert re.fullmatch(r"actions/[a-z/-]+@[a-f0-9]{40}", step["uses"])
    upload, = (s for s in job["steps"] if s.get("uses", "").startswith("actions/upload-artifact"))
    assert upload["if"] == "steps.tree.outputs.request_id != ''"
    assert upload["with"]["path"] == "${{ runner.temp }}/target-review"
