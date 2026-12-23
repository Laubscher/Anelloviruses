"""Download the same set of representatives in the two reading modes."""
import json

import pytest

from scanellome_db import group_check, representative_alignments as alignments
from scanellome_db.candidate_pages import render_catalog, sha256, tree_inputs
from scanellome_db.visualization.protein import translate_preview
from test_candidate_pages import GENUS, apply_plan, make_plan, pages, snapshot_bundle
from test_group_check import mock_fasttree, mock_results
from test_no_hit_tree import ACC, SEQ, fixture


def whole(tmp_path, engine=mock_results):
    bundle, supplied = fixture()
    retained, _ = tree_inputs(GENUS, bundle)
    seqs = {k: v[0] for k, v in retained.items()} | {ACC: SEQ}
    fasta = group_check.canonical_fasta(seqs)
    (tmp_path / "input.fa").write_bytes(fasta)
    nt = supplied["group_review"]["newick"].replace(")0.98:", ")85/95:").replace(
        "XY100002:0.2", f"(XY100002:0.1,{ACC}:0.2)88/92:0.1")
    engine(tmp_path, nt, nt.replace("88/92", "80/98"))
    raw = group_check.pair_from_work(tmp_path, GENUS, fasta,
                                     {k: dict(group="A", species="toy") for k in retained}, {ACC: SEQ})
    for i, (key, name) in enumerate(alignments.SOURCES.items()):
        gap = "-" if i == 0 else "---"
        text = ""
        for acc, seq in reversed(list(seqs.items())):
            row = translate_preview(seq, acc)[i]
            text += f">{acc}\n{gap + row if acc != ACC else row + gap}\n"
        (tmp_path / name).write_text(text)
        raw["iqtree"]["alignment_sha256"][key] = sha256(text.encode())
    out = tmp_path / "trees"
    out.mkdir()
    alignments.copy_whole(tmp_path, out, raw)
    supplied.update(group_review=raw, whole_alignments=alignments.read_whole(out, raw))
    return bundle, supplied


@pytest.mark.parametrize("engine", [mock_results, mock_fasttree])
def test_whole_downloads_filter_both_pending_and_nonrepresentative_rows(tmp_path, pages, engine):
    bundle, supplied = whole(tmp_path, engine)
    files = make_plan(pages, bundle, supplied)
    for suffix, peptides in [("aa", ["MK", "MG", "MF"]), ("nt", ["ATGAAA", "ATGGGG", "ATGTTT"])]:
        path = f"alphatorquevirus/representatives-{suffix}.fasta"
        for page in ("index", "alphatorquevirus"):
            doc = files[f"candidates/{page}.html"].decode()
            assert doc.count(f'href="{path}"') == 1
            assert f'download="Alphatorquevirus_2026.1_representatives_{suffix.upper()}.fasta"' in doc
        rows = files["candidates/" + path].decode().splitlines()
        assert rows[1::2] == peptides
        assert rows[::2] == bundle["files"]["representatives.fasta"].decode().splitlines()[::2]
    apply_plan(pages, files)
    entries = json.loads(files["candidates/catalog.json"])["genera"]
    assert "representatives-aa.fasta" in render_catalog(entries, pages=pages)
    (pages / "candidates/alphatorquevirus/representatives-nt.fasta").write_text("stale")
    assert "Representative alignments" not in render_catalog(entries, pages=pages)


def test_unavailable_or_stale_does_not_link_old_pair(tmp_path, pages):
    bundle, supplied = whole(tmp_path)
    assert b"Representative alignments" not in make_plan(pages, bundle)["candidates/index.html"]
    supplied["whole_alignments"]["nt"] += b"\n"
    with pytest.raises(ValueError, match="checksum"):
        make_plan(pages, bundle, supplied)
    (tmp_path / "trees/aligned-aa.fasta").unlink()
    with pytest.raises(ValueError, match="Missing"):
        alignments.read_whole(tmp_path / "trees", supplied["group_review"])


def test_known_omission_is_explicit_and_never_invented():
    bundle = snapshot_bundle()
    data = {"aa": b">XY100001\nM-K\n", "nt": b">XY100001\nATG---AAA\n"}
    iq = dict(alignment_sha256={k: sha256(v) for k, v in data.items()})
    files = {}
    with pytest.raises(ValueError, match="Missing representative"):
        alignments.build(GENUS, bundle, {}, {"XY100001"}, data, iq, files)
    descriptor = dict(omitted_records=[dict(accession="XY100003")])
    pair = alignments.build(GENUS, bundle, descriptor, {"XY100001"}, data, iq, files)
    entry = dict(bundle["state"], state_sha256=bundle["state_sha256"], representatives=2,
                 representative_alignments=pair)
    links = alignments.links(GENUS, entry, pending=files)
    assert "1/2 aligned" in links and "omitted XY100003" in links
    assert not alignments.links(GENUS, dict(entry, state_sha256="f" * 64), pending=files)
    data["nt"] = b">XY100001\nATGAAA---\n"
    iq["alignment_sha256"]["nt"] = sha256(data["nt"])
    with pytest.raises(ValueError, match="codon projection"):
        alignments.build(GENUS, bundle, descriptor, {"XY100001"}, data, iq, files)
