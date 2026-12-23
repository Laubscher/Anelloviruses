import json

from scanellome_db.config import GENERA
from scanellome_db.core import accession, read_fasta
from scanellome_db.candidate_state import json_bytes, sha
from scanellome_db.curation_clusters import assign, rank_projected
from scanellome_db.genus_overlay import apply_overlay
from test_genus_overlay import ACC, example


def row(key, changes=0, group="A", species="Unclassified"):
    header = (f"{key},GENUS=Betatorquevirus,GROUP={group},SPECIES={species},"
              "GENOTYPE=n/a,HOST=Example_host,ICTV=False")
    return header, "ATG" + "CAG" * changes + "CAA" * (48 - changes) + "TAA"


def test_first_covered_is_reranked_without_changing_prior_leaders_or_species():
    records = {
        "A1": row("A1", 10, species="Betatorquevirus_homini1"),
        "B1": row("B1", 1, species="Betatorquevirus_homini2"),
        "C1": row("C1", group="B"),
        "P1": row("P1", 2),
        "Q1": row("Q1"),
    }
    before = dict(records)
    assert assign(records, {"P1", "Q1"}, {"A1", "B1", "C1"}, {"P1"},
                  previous_links={"Q1": "A1", "P1": "P1"}) == {"P1": "P1", "Q1": "B1"}
    assert records == before


def test_newly_selected_projected_leader_is_visible_to_already_covered_members():
    records = {"A1": row("A1", 3), "B1": row("B1", 1), "Q1": row("Q1")}
    links = {"B1": "B1", "Q1": "A1"}
    assert rank_projected(records, {"A1"}, links, links) == {"B1": "B1", "Q1": "B1"}
    assert links["Q1"] == "A1"


def test_confirmed_species_and_provisional_labels_do_not_mix_across_panels():
    species = "Betatorquevirus_homini1"
    records = {
        "A1": row("A1", 2, species=species),
        "A2": row("A2", 1, species=species),
        "B1": row("B1", species="Betatorquevirus_homini2"),
        "C1": row("C1", group="B", species=species),
        "P1": row("P1", species="Unclassified-TTMV-test"),
        "Q1": row("Q1", species=species),
    }
    assert rank_projected(records, {"A1", "A2", "B1", "C1"}, {"Q1": "A1", "P1": "P1"}, {}) == {
        "Q1": "A2", "P1": "P1"}


def test_exact_ties_prefer_prior_if_still_eligible_then_lexical_accession():
    records = {key: row(key) for key in ("A1", "B1", "Q1")}
    links = {"Q1": "B1"}
    for previous, expected in (({}, "A1"), ({"Q1": "B1"}, "B1"), ({"Q1": "Z1"}, "A1")):
        assert rank_projected(records, {"B1", "A1"}, links, previous) == {"Q1": expected}


def test_refresh_and_regular_cycle_preserve_the_old_projection_on_ties(repo):
    genus = GENERA["beta"]
    _, _, _, (tree, size) = example(repo, genus)
    key = accession(read_fasta(repo.fasta / (genus + "_2025.3.fasta"))[0][0])
    duplicate = "ZZ999999"
    data = tree["all_sequences.fasta"]
    data += data.replace((">" + key + ",").encode(), (">" + duplicate + ",").encode())
    desc = json.loads(tree["tree_snapshot.json"])
    desc["representatives"] = sorted([key, duplicate])
    desc["sha256"] = sha(data)
    tree.update({"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(desc)})
    previous = dict(curation_links={ACC: duplicate})
    projected, n = apply_overlay(repo, genus, tree, size + 1, previous=previous)
    assert json.loads(projected["tree_snapshot.json"])["curation_links"] == {ACC: duplicate}
    assert apply_overlay(repo, genus, projected, n) == (projected, n)
