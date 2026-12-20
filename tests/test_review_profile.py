from html import unescape
import json
import re

from scanellome_db.candidate_pages import _open_accessions_link, render_review
from scanellome_db.candidate_state import json_bytes, sha
from test_review_panel import held

GENUS = "Alphatorquevirus"
ACC = "XY123456"
HEADER = ACC + ",GENUS=" + GENUS + ",GROUP=3b,SPECIES=" + GENUS + "_homin1,GENOTYPE=E1,HOST=Pan_troglodytes,ICTV=False"


def render(row, *, files=None, history=None):
    files = dict(files or {})
    files["review.json"] = json_bytes({"records": {"case": row}})
    state = {"generation": 2, **{name.split(".")[0] + "_sha256": sha(raw) for name, raw in files.items()}}
    page = render_review(GENUS, {"files": files, "state": state, "review_history": history})
    raw = re.search(r'data-profile="([^"]+)"', page)[1]
    return page, json.loads(unescape(raw))


def test_overview_uses_review_header_without_tree_and_preserves_distinct_hosts():
    sample = dict(source_host="Homo sapiens", isolate="sample-4", collection_date="2022", country="Switzerland")
    row = held(ACC, reasons=["terminal_qc:invalid_orf"], headers=[HEADER])
    page, profile = render(row, files={"samples.json": json_bytes({ACC + ".1": sample})})
    assert profile == dict(group="E", species="homin1", origin="At review", genotype="E1", ictv="False",
                           host="Pan troglodytes", source="Homo sapiens", isolate="sample-4",
                           collection_date="2022", country="Switzerland")
    assert all(f'id="{k}"' in page for k in ("modeOverview", "modeAA", "modeNT", "recordOverview"))
    assert "data-accept=" not in page


def test_overview_does_not_guess_species_or_copy_other_sample_versions():
    row = held(ACC, headers=[ACC + ".1"], reasons=["no_hit"])
    sample = dict(source_host="Homo sapiens", country="Italy", collection_date="2021")
    data = {"samples.json": json_bytes({ACC + ".2": sample})}
    _, profile = render(row, files=data, history={ACC: dict(sample, accession_version=ACC + ".3")})
    assert profile == {"origin": "Unassigned"}
    _, profile = render(row, history={ACC: dict(sample, accession_version=ACC + ".1")})
    assert profile["country"] == "Italy"
    row.update(recheck={"species": GENUS + "-homin1", "reference": "XY123459"})
    _, profile = render(row)
    assert profile == {"species": "homin1", "origin": "Proposed", "reference": "XY123459"}


def test_same_version_uses_current_metadata_and_does_not_relabel_earlier_reviews():
    row = held(ACC, headers=[HEADER], sequence_sha256=sha(b"ACTG"))
    fasta = (">" + HEADER.replace("E1,", "E2,") + "\nACTG\n").encode()
    _, profile = render(row, files={"all_sequences.fasta": fasta})
    assert profile["genotype"] == "E2" and profile["origin"] == "Candidate"
    row["sequence_sha256"] = "0" * 64
    _, previous = render(row, files={"all_sequences.fasta": fasta})
    assert previous["genotype"] == "E1" and previous["origin"] == "At review"


def test_possible_multiple_species_have_no_inferred_genotype_or_ictv():
    screen = {"status": "incomplete", "species": [GENUS + "-homin1", GENUS + "-homin2%3"]}
    page, profile = render(held(ACC, recombination=screen))
    assert profile == {"species": "homin1, homin2/3", "origin": "Possible matches"}
    assert "data-accept=" not in page


def test_catalog_counts_a_watch_once_and_ignores_withdrawals():
    entry = held(ACC, status="validated")
    ledger = dict(records={"case": entry}, monitored={ACC: dict(review_id="case", attention=True)})

    def link():
        return _open_accessions_link(GENUS, None, {"candidates/alphatorquevirus/review.json": json_bytes(ledger)})

    assert ">1</a>" in link()
    ledger["records"]["other"] = held(ACC)
    assert ">1</a>" in link()
    del ledger["records"]["other"]
    ledger["withdrawn"] = {ACC: {}}
    assert ">0</a>" in link()
