"""Candidate Pages follow authoritative state without changing release files."""

import base64
from copy import deepcopy
import gzip
import json
from pathlib import Path
import re

import pytest

from scanellome_db.candidate_pages import (
    candidate_navigation, encoded, plan, sha256, validate_state,
)
from scanellome_db.publication import read_fasta
from scanellome_db.visualization.protein import translate_preview
from scanellome_db.visualization.render_pages import COLORS, render


GENUS = "Alphatorquevirus"
COMMIT = "a" * 40


def state_bundle(ids=(1, 2, 3), *, generation=1, parent=None, review=0):
    source = {1: "ATGAAATAA", 2: "ATGCCCTAA", 3: "ATGGGGTAA", 4: "ATGTTTTAA"}
    fasta = "".join(
        f">XY10000{i},GENUS={GENUS},GROUP=1,SPECIES={GENUS}_homin1,GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True\n{source[i]}\n"
        for i in ids
    ).encode()
    files = {
        "representatives.fasta": fasta, "review.json": encoded({"records": {}}),
        "review.tsv": b"accession\treason\n", "members.json": encoded({}),
    }
    state = {
        "schema": "scanellome-candidate-state-v1", "genus": GENUS,
        "target_version": "2026.1", "generation": generation,
        "parent_state_sha256": parent, "base_commit": COMMIT,
        "counts": {"representatives": len(ids), "open_review": review},
    }
    for name, key in (("representatives.fasta", "representatives_sha256"),
                      ("review.json", "review_sha256"), ("review.tsv", "review_tsv_sha256"),
                      ("members.json", "members_sha256")):
        state[key] = sha256(files[name])
    files["state.json"] = encoded(state)
    return {"state": state, "files": files, "state_sha256": sha256(files["state.json"])}


def tree_record(bundle):
    records = read_fasta(bundle["files"]["representatives.fasta"], GENUS)
    ids = list(records)
    tips = [dict(name=key, node_attrs={"div": 0.1, "species": {"value": tags["SPECIES"]},
                 "group": {"value": "A"}, "representative": {"value": "Representative"}})
            for key, (_seq, tags) in records.items()]
    fasta = {}
    for label, index in (("aa", 0), ("codons", 1)):
        text = "".join(f">{key}\n{translate_preview(seq, key)[index]}\n" for key, (seq, _) in records.items())
        fasta[label] = base64.b64encode(gzip.compress(text.encode(), mtime=0)).decode()
    return {
        "name": GENUS, "version": "2026.1", "repVersion": "2026.1", "revision": COMMIT,
        "n": len(ids), "r": len(ids), "unique": len(ids), "species": {GENUS + "_homin1": len(ids)},
        "aligner": "test", "method": "test", "fasttree": "test", "alternatives": 0,
        "newick": "(" + ",".join(key + ":0.1" for key in ids) + ");",
        "json": {"version": "v2", "meta": {"title": GENUS + " candidate"},
                 "tree": {"name": "root", "node_attrs": {"div": 0}, "children": tips}},
        "fasta": fasta, "proposed_metadata": {key: tags for key, (_, tags) in records.items()},
        "provenance": {"fasta": "representatives.preview.fasta", "files": {
            "representatives.preview.fasta": bundle["state"]["representatives_sha256"]}},
        "preview": {"label": "Provisional tree - review required", "input_kind": "candidate_representatives",
                    "candidates": len(ids), "references": 0, "source_label": "candidate-state"},
    }


@pytest.fixture
def pages(tmp_path):
    pages = tmp_path / "pages"
    pages.mkdir()
    (pages / "index.html").write_text('<html><nav aria-label="Phylogenies"><button id="home">Catalogue</button></nav>'
                                      '<a href="https://github.com/Laubscher/Anelloviruses/releases/tag/Alphatorquevirus_2025.3">Alphatorquevirus_2025.3</a></html>')
    (pages / "phylogeny").mkdir()
    (pages / "phylogeny/alphatorquevirus.html").write_bytes(b"published-tree")
    return pages


def apply_plan(pages, files):
    for relative, content in files.items():
        target = pages / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(content)


def make_plan(pages, state, tree=None, latest=None):
    return plan(pages, {GENUS: state}, {GENUS: tree},
                latest_states={GENUS: latest or state}, producer_commit=COMMIT)


def payload(page):
    return json.loads(re.search(rb'id="payload">([^<]+)</script>', page)[1])


def test_public_candidate_plan_keeps_release_pages_and_tree_data(pages):
    state = state_bundle()
    tree = tree_record(state)
    before = deepcopy(tree)
    result = make_plan(pages, state, tree)
    assert all(path == "index.html" or path.startswith("candidates/") for path in result)
    assert (pages / "phylogeny/alphatorquevirus.html").read_bytes() == b"published-tree"
    assert b"Alphatorquevirus_2025.3" in result["index.html"]
    assert b'id="candidatesNav"' in result["index.html"]
    document = result["candidates/alphatorquevirus.html"]
    embedded = payload(document)["sets"][GENUS.lower()]
    assert embedded["json"] == tree["json"]
    assert embedded["fasta"] == tree["fasta"]
    assert tree == before
    assert b"Current candidate generation 1" in document
    assert b'href="alphatorquevirus/representatives.fasta"' in document
    assert b'href="viewer-source.zip"' in document
    assert result["candidates/alphatorquevirus/representatives.fasta"] == state["files"]["representatives.fasta"]


def test_unchanged_input_keeps_previous_successful_tree_after_tool_failure(pages):
    first = state_bundle()
    apply_plan(pages, make_plan(pages, first, tree_record(first)))
    second = state_bundle(generation=2, parent=first["state_sha256"], review=1)
    result = make_plan(pages, second, {"error": "MAFFT failed"})
    document = result["candidates/alphatorquevirus.html"]
    assert b"Current candidate generation 2. Tree built from generation 1." in document
    entry = json.loads(result["candidates/catalog.json"])["genera"][GENUS]
    assert entry["tree_status"] == "current"
    assert entry["open_review"] == 1


def test_added_candidates_keep_only_clearly_labeled_previous_tree(pages):
    first = state_bundle()
    apply_plan(pages, make_plan(pages, first, tree_record(first)))
    second = state_bundle((1, 2, 3, 4), generation=2, parent=first["state_sha256"])
    result = make_plan(pages, second)
    document = result["candidates/alphatorquevirus.html"]
    assert b"Showing the previous compatible tree from generation 1" in document
    assert payload(document)["sets"][GENUS.lower()]["n"] == 3
    assert json.loads(result["candidates/catalog.json"])["genera"][GENUS]["representatives"] == 4


def test_explicitly_removed_member_invalidates_previous_tree(pages):
    first = state_bundle()
    apply_plan(pages, make_plan(pages, first, tree_record(first)))
    second = state_bundle((1, 3), generation=2, parent=first["state_sha256"], review=1)
    result = make_plan(pages, second)
    assert b'id="payload"' not in result["candidates/alphatorquevirus.html"]
    assert b"No compatible tree is available" in result["candidates/alphatorquevirus.html"]
    assert b"XY100002" not in result["candidates/alphatorquevirus/representatives.fasta"]


def test_stale_state_and_forged_generation_are_rejected(pages):
    first = state_bundle()
    second = state_bundle(generation=2, parent=first["state_sha256"])
    with pytest.raises(ValueError, match="changed after"):
        make_plan(pages, first, latest=second)
    apply_plan(pages, make_plan(pages, second, tree_record(second)))
    with pytest.raises(ValueError, match="older or conflicting"):
        make_plan(pages, first)
    conflicting = state_bundle(generation=2, parent=first["state_sha256"], review=2)
    with pytest.raises(ValueError, match="older or conflicting"):
        make_plan(pages, conflicting)


def test_foreign_files_and_spoofed_tree_input_are_rejected(pages):
    state = state_bundle()
    state["files"]["../../FASTA/Alphatorquevirus_2026.1.fasta"] = b"bad"
    with pytest.raises(ValueError, match="Unexpected candidate file"):
        validate_state(GENUS, state)
    state = state_bundle()
    tree = tree_record(state)
    tree["provenance"]["files"]["representatives.preview.fasta"] = "f" * 64
    with pytest.raises(ValueError, match="tree input checksum"):
        make_plan(pages, state, tree)
    state["files"]["review.tsv"] += b"XY1\tchanged\n"
    with pytest.raises(ValueError, match="checksum"):
        make_plan(pages, state)


def test_public_review_links_resolve_to_verified_sequence_downloads(pages):
    from scanellome_db.candidate_state import empty_review, observe_review, review_table

    state = state_bundle()
    review, sequences = empty_review(GENUS), {}
    observe_review(review, sequences, accession="XY100009", sequence="ATGCCCTAA",
                   reasons=["terminal_review"], origin="candidate_test")
    state["files"].update(sequences)
    state["files"]["review.json"] = encoded(review)
    state["files"]["review.tsv"] = review_table(review)
    state["state"]["review_sha256"] = sha256(state["files"]["review.json"])
    state["state"]["review_tsv_sha256"] = sha256(state["files"]["review.tsv"])
    state["state"]["counts"]["open_review"] = 1
    state["files"]["state.json"] = encoded(state["state"])
    state["state_sha256"] = sha256(state["files"]["state.json"])
    result = make_plan(pages, state, tree_record(state))
    entry = next(iter(review["records"].values()))
    relative = "candidates/alphatorquevirus/" + entry["sequence_file"]
    assert result[relative] == sequences[entry["sequence_file"]]
    assert entry["sequence_file"].encode() in result["candidates/alphatorquevirus/review.html"]
    assert b"XY100009" not in result["candidates/alphatorquevirus/representatives.fasta"]


def test_navigation_is_idempotent_and_survives_release_catalog_render(pages):
    initial = (pages / "index.html").read_text()
    assert candidate_navigation(candidate_navigation(initial)) == candidate_navigation(initial)
    (pages / "candidates").mkdir()
    (pages / "candidates/index.html").write_text("Candidates")
    index = "".join(f'<a href="https://github.com/Laubscher/Anelloviruses/releases/tag/{name}_2025.3">{name}</a>' for name in COLORS)
    rendered = render(pages, "catalog", {}, index=index)
    assert rendered.count('id="candidatesNav"') == 1
    assert 'href="candidates/index.html"' in rendered
