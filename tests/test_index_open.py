"""The candidate index counts open accessions without changing its JSON snapshots."""

import json

from scanellome_db.candidate_pages import encoded, sha256
from scanellome_db.github_auth import refresh_pages
from test_candidate_pages import GENUS, apply_plan, make_plan, pages, state_bundle


INDEX = "candidates/index.html"
CATALOG = "candidates/catalog.json"
PREFIX = "candidates/alphatorquevirus/"
LINK = b'<a href="alphatorquevirus/review.html">2</a>'


def _bundle():
    bundle = state_bundle(review=3)
    state, files = bundle["state"], bundle["files"]
    records = {}
    for index, (accession, status, kind) in enumerate((
        ("AA100001", "open", "download"), ("AA100001", "open", "orf1"),
        ("AA100002", "open", "download"), ("AA100003", "validated", "download"),
        ("AA100002", "superseded", "orf1"),
    )):
        raw = f">{accession}\n{'A' * (index + 1)}\n".encode()
        key = sha256(raw)
        path = f"sequences/{key}.fasta"
        files[path] = raw
        records[key] = dict(accession=accession, status=status, kinds=[kind],
                            sequence_file=path, file_sha256=key, reasons=["other_genus"])
    files["review.json"] = encoded({"records": records})
    state["review_sha256"] = sha256(files["review.json"])
    files["state.json"] = encoded(state)
    bundle["state_sha256"] = sha256(files["state.json"])
    return bundle


def test_catalogue_counts_distinct_open_accessions_and_preserves_raw_counts(pages):
    old = pages / PREFIX
    old.mkdir(parents=True)
    (old / "review.json").write_text('{"records": {}}')
    files = make_plan(pages, _bundle())
    assert b"<th>Open accessions</th>" in files[INDEX] and LINK in files[INDEX]
    assert json.loads(files[CATALOG])["genera"][GENUS]["open_review"] == 3
    assert json.loads(files[PREFIX + "state.json"])["counts"]["open_review"] == 3
    before = files[INDEX]
    files[INDEX] = before.replace(LINK, b"3").replace(b"Open accessions", b"Open review")
    apply_plan(pages, files)
    changes = refresh_pages(pages, current_states={})
    assert changes[INDEX] == before
    assert not any(name.endswith((".json", ".tsv", ".fasta")) for name in changes)
    apply_plan(pages, changes)
    assert INDEX not in refresh_pages(pages, current_states={})


def test_unavailable_count_differs_from_a_genuine_zero(pages):
    files = make_plan(pages, state_bundle())
    assert b'<a href="alphatorquevirus/review.html">0</a>' in files[INDEX]
    apply_plan(pages, files)
    (pages / PREFIX / "review.json").unlink()
    changes = refresh_pages(pages, current_states={})
    assert b"Review count unavailable" in changes[INDEX]
    assert CATALOG not in changes
    apply_plan(pages, changes)
    assert INDEX not in refresh_pages(pages, current_states={})
