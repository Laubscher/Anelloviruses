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


def test_historical_placeholders_are_not_new_names():
    from scanellome_db.species_numbering import next_provisional

    for genus, code, floors in [
        (B, "TTMV", dict(A=12, B=6, C=6, D=16, E=4, F=17, G=34, J=1, K=47)),
        (G, "TTMDV", dict(A=8, B=27, C=12, D=3, E=2)),
    ]:
        for group, floor in floors.items():
            prefix = "Unclassified-" + code + "-"
            for number in [*range(1, floor + 1), floor + 2]:
                with pytest.raises(ValueError, match="reserved"):
                    verify_number(genus, group, f"{prefix}{number:03d}{group}", [])
            name = f"{prefix}{floor+1:03d}{group}"
            assert next_provisional(genus, group, []) == name
            verify_number(genus, group, name, [])
            assert next_provisional(genus, group, [name.lower()]) == f"{prefix}{floor+2:03d}{group}"


def test_provisional_series_are_independent_and_never_wrap():
    from scanellome_db.species_numbering import next_provisional

    labels = ["Unclassified-TTMV-001", "Unclassified-TTMV-026F",
              "Unclassified-TTMDV-999B", "Unclassified-TTMV-047K", B + "-homini617"]
    assert next_provisional(B, "F", labels) == "Unclassified-TTMV-027F"
    assert next_provisional(B, "B", labels) == "Unclassified-TTMV-007B"
    assert next_provisional(B, "H", labels) == "Unclassified-TTMV-001H"
    assert next_provisional(B, "NA", labels) is None
    assert next_provisional(G, "B", labels) is None
    assert proposals(B, ["F"], labels)["F"] == [B + "-homini618"]
    with pytest.raises(ValueError):
        verify_number(B, "F", "Unclassified-TTMV-018F", labels)


def test_retired_species_need_a_migration_instead_of_a_no_hit():
    labels = [B + "_homini415", "Unclassified-TTMV-018F"]
    assert proposals(B, ["D"], labels)["D"] == [B + "-homini417"]
    with pytest.raises(ValueError):
        verify_number(B, "D", B + "-homini416", labels)
    for number in (34, 50):
        with pytest.raises(ValueError):
            verify_number(G, "B", G + "-homidi" + str(number), [G + "-homidi" + str(number - 1)])
