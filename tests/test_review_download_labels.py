"""The two FASTA downloads in a review keep their original URLs and bytes."""

from copy import deepcopy
import hashlib
import json

import pytest

from scanellome_db.candidate_pages import render_review
from scanellome_db.github_auth import refresh_pages


def example():
    rows, files = {}, {}
    for key, kinds, length in [
        ("PX206785", ["download"], 2410),
        ("PX206785", ["orf1"], 2016),
        ("AA100001", ["orf1", "download"], 503),
        ("AA100002", None, 521),
    ]:
        seq = b"A" * length
        digest = hashlib.sha256(seq).hexdigest()
        name = f"sequences/{digest}.fasta"
        files[name] = b">" + digest.encode() + b"\r\n" + seq[:200] + b"\r\n" + seq[200:] + b"\r\n"
        rows[digest] = dict(accession=key, status="open", sequence_file=name, reasons=["no_hit"])
        if kinds:
            rows[digest]["kinds"] = kinds
    state = {"generation": 5}
    files["state.json"] = json.dumps(state).encode()
    files["review.json"] = json.dumps({"records": rows}).encode()
    return {"state": state, "files": files}


def test_review_fasta_labels_lengths_and_filenames():
    bundle = example()
    before = deepcopy(bundle)
    html = render_review("Betatorquevirus", bundle)
    assert "<th>FASTA</th>" in html
    for row in json.loads(bundle["files"]["review.json"])["records"].values():
        suffix, label = {
            ("download",): ("download", "Downloaded sequence (2,410 nt)"),
            ("orf1",): ("ORF1", "Extracted ORF1 (2,016 nt)"),
            ("orf1", "download"): ("download_ORF1", "Downloaded sequence = extracted ORF1 (503 nt)"),
            (): ("sequence", "Sequence (521 nt)"),
        }[tuple(row.get("kinds", []))]
        assert (f'download="{row["accession"]}_{suffix}.fasta" '
                f'href="{row["sequence_file"]}">{label}</a>') in html
    assert bundle == before


def test_review_ui_refresh_uses_published_files_and_preserves_tree_links(tmp_path):
    root = tmp_path / "candidates/betatorquevirus"
    (root / "sequences").mkdir(parents=True)
    for name, raw in example()["files"].items():
        (root / name).write_bytes(raw)
    page = root / "review.html"
    page.write_text('<th>Sequence</th><a href="../betatorquevirus-whole.html?no_hit=PX206785">PX206785</a>')
    changes = refresh_pages(tmp_path, current_states={})
    assert set(changes) == {"candidates/betatorquevirus/review.html", "candidates/viewer-source.zip"}
    html = changes["candidates/betatorquevirus/review.html"]
    assert b"Downloaded sequence (2,410 nt)" in html and b"Extracted ORF1 (2,016 nt)" in html
    assert b"betatorquevirus-whole.html?no_hit=PX206785" in html
    page.write_bytes(html)
    assert "candidates/betatorquevirus/review.html" not in refresh_pages(tmp_path, current_states={})


def test_review_ui_refresh_rejects_external_files(tmp_path):
    root = tmp_path / "candidates/betatorquevirus"
    root.mkdir(parents=True)
    (root / "review.html").write_text("<th>Sequence</th>")
    (root / "state.json").write_text('{"generation":1}')
    (root / "review.json").write_text('{"records":{"a":{"sequence_file":"../other.fasta"}}}')
    with pytest.raises(ValueError, match="Invalid review sequence path"):
        refresh_pages(tmp_path, current_states={})
