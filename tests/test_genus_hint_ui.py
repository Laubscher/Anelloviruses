"""A genus suggestion is read-only evidence for one pending ORF1."""

import json

import pytest

from scanellome_db.unclassified import PREFIX, export, local_reader
from scanellome_db.unclassified_view import render as listing
from test_review_panel import held, render as board
from test_unclassified_candidates import ACC, pending


HINT = dict(genus="Betatorquevirus", group="K", method="clade_and_study", reference_count=3)


def test_only_the_open_orf1_hint_appears_on_the_board():
    download = held(ACC, reasons=["no_hit"], kinds=["download"], genus_hint=dict(HINT, group="Z"))
    orf = held(ACC, reasons=["no_hit"], genus_hint=HINT)
    page = board([download, orf], no_hits=[ACC])
    assert page.count("Provisional genus Betatorquevirus, group K.") == 1
    assert "group Z" not in page and "Tree and study agree (3 references)." in page
    assert 'data-species="Unclassified"' in page and 'data-codes="no_hit"' in page
    assert f"betatorquevirus-whole.html?no_hit={ACC}" in page
    assert "1 distinct accessions in open review" in page
    assert "Provisional genus" not in board([dict(orf, status="rejected")])
    assert "Provisional genus" not in board([dict(orf, reasons=["multiple_species"])])


def test_unclassified_html_preserves_the_fasta_and_blank_draft(pending):
    read = local_reader(pending.root)
    _, original = export(read)
    path = pending.root / PREFIX / "review.json"
    data = json.loads(path.read_bytes())
    row = next(r for r in data["records"].values() if "orf1" in r["kinds"])
    row["genus_hint"] = dict(HINT, group="NA")
    path.write_text(json.dumps(data))
    rows, fasta = export(read)
    assert fasta == original
    page = listing(rows)
    assert "Provisional genus Betatorquevirus, group unresolved." in page
    assert "Tree and study agree" in page and 'value="Betatorquevirus"' not in page
    assert page.count("<input ") == 2 and "1 ORF1 sequence" in page
    assert "Betatorquevirus" not in page.split("<script>")[1]


@pytest.mark.parametrize("method,summary", [
    ("conflict", "Conflicting genus evidence"),
    ("partial", "Check ORF1 completeness"),
    ("unresolved", "No clear genus match"),
    ("unavailable", "Genus prediction unavailable"),
])
def test_uncertainty_does_not_display_a_winner(method, summary):
    hint = dict(HINT, method=method)
    page = listing([dict(accession=ACC, length=1530, genus_hint=hint)])
    assert summary in page and "Provisional genus" not in page
    assert "Betatorquevirus" not in page


def test_conflicting_evidence_keeps_the_original_study_label_separate():
    study = dict(study_label="Published label", reported_genus="Alphatorquevirus",
                 doi="10.1234/example", genbank_orf1_nt="1800", partial="0")
    page = listing([dict(accession=ACC, length=1800, study=study, genus_hint=dict(HINT, method="conflict"))])
    assert "Reported genus <i>Alphatorquevirus</i>" in page
    assert "Conflicting genus evidence." in page and "Provisional genus" not in page
    assert 'value="Alphatorquevirus"' not in page


def test_escaped_hints_on_both_pages():
    hint = dict(HINT, genus="Genus<script>", group="A&Z")
    for page in (listing([dict(accession=ACC, length=1600, genus_hint=hint)]),
                 board([held(ACC, reasons=["no_hit"], genus_hint=hint)])):
        assert "Genus&lt;script&gt;" in page and "A&amp;Z" in page
        assert page.count("<script>") == 1
