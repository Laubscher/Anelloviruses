import pytest
from scanellome_db.species_numbering import proposals, verify_number, committed_names, named_species
from scanellome_db.config import GENERA

A, B, G = [GENERA[name] for name in ("alpha", "beta", "gamma")]


def test_beta_uses_group_series_and_never_recycles_gaps_or_old_taxa():
    labels = [B + s for s in ("_homini3", "-homini42", "-homini112", "-homini306",
                               "_homini801", "-homini924", "-homini946", "-TTMV-047K")]
    chosen = proposals(B, ["A", "B", "C", "J", "K", "NA", "Z"], labels)
    for group, number in [("A", 113), ("B", 201), ("C", 307), ("J", 802), ("K", 947), ("NA", 43)]:
        target = f"{B}-homini{number}"
        assert chosen[group] == [target]
        verify_number(B, group, target, labels)
    assert chosen["Z"] == []
    for name in ("homini925", "homini948", "homini113", "homini0947", "homin947"):
        with pytest.raises(ValueError):
            verify_number(B, "K", B + "-" + name, labels)
    assert proposals(B, ["A"], [B + "-homini199"])["A"] == []


def test_merged_historical_and_candidate_numbers_are_all_reserved():
    for sep in ("%", "/", "&"):
        alpha = [A + "-homin35", A + "_homin21" + sep + "47", A + "-Cerco7"]
        assert proposals(A, ["A","NA"], alpha) == {
            "A": [A + "-homin48"], "NA": [A + "-homin48", A + "-cerco8"]}
    gamma = [G + "-homidi65", G + "_homidi40"]
    first = G + "-homidi66"
    assert proposals(G, ["A", "B"], gamma) == {"A": [first], "B": [first]}
    with pytest.raises(ValueError):
        verify_number(G, "B", first, gamma + [first])
    assert proposals(G, ["C"], gamma + [first])["C"] == [G + "-homidi67"]


def test_publication_and_persistence_read_same_old_numbers():
    def git(*args):
        if args[0] == "ls-tree":
            return b"FASTA/Betatorquevirus_2025.3.fasta\0src/db_Betatorquevirus-A/Betatorquevirus-homini109/XX1.fasta\0"
        assert args == ("show", "sha:FASTA/Betatorquevirus_2025.3.fasta")
        return b">XX1,SPECIES=Betatorquevirus_homini110\nATG\n"
    names = committed_names(B, "sha", git)
    assert {B + "-homini109", B + "_homini110"} == names
    names.update(named_species(b">XX2,SPECIES=Betatorquevirus_homini111,HOST=Homo_sapiens\nATG\n"))
    assert proposals(B, ["A"], names) == {"A": [B + "-homini112"]}
