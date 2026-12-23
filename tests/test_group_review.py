import copy

import pytest

from scanellome_db.visualization.group_review import review_groups


def leaf(key, group, species, rep="Other accession"):
    attrs = dict(species={"value": species}, group={"value": group}, representative={"value": rep})
    return {"name": key, "node_attrs": attrs}


def branch(*children, support=None):
    return {"children": list(children), "node_attrs": {"support": {"value": support}}}


def tips():
    return (
        leaf("X2", "B", "species_x"),
        leaf("X1", "B", "species_x", "Representative"),
        leaf("F1", "F", "species_f"),
        leaf("F2", "F", "species_f"),
        leaf("B1", "B", "species_b"),
        leaf("C1", "C", "species_c"),
        leaf("D1", "D", "species_d"),
    )


def test_same_split_from_either_side_of_artificial_root():
    x, y, f, g, b, c, d = tips()
    target = branch(x, y, support=0.91)
    trees = [
        branch(branch(branch(target, f), g), b, c, d),
        branch(branch(g, branch(f, target)), branch(b, c, d)),
        branch(f, branch(target, branch(g, branch(c, b, d)))),
        branch(x, branch(y, branch(f, branch(g, branch(b, c, d)), support=0.91))),
    ]
    for tree in trees:
        original = copy.deepcopy(tree)
        assert review_groups(tree) == [
            dict(species="species_x", group="B", neighbour="F", accessions=["X1", "X2"],
                 representatives=["X1"], support=0.91, surrounding=2)
        ]
        assert tree == original


def test_no_sister_polytomy_or_split_species_alerts():
    x, y, f, g, b, c, d = tips()
    for side in [
        branch(branch(x, y), branch(f, g)),
        branch(branch(x, y), f, g),
        branch(branch(f, x), branch(g, y)),
    ]:
        assert review_groups(branch(b, c, d, side)) == []


@pytest.mark.parametrize("label", ["Unclassified", "Unclassified-TTMV-007B"])
def test_unclassified_tips_never_trigger_a_species_alert(label):
    x, y, f, g, b, c, d = tips()
    tree = branch(branch(branch(branch(x, y), f), g), b, c, d)
    assert review_groups(tree)[0]["species"] == "species_x"
    for tip in (x, y):
        tip["node_attrs"]["species"]["value"] = label
    assert review_groups(tree) == []


def test_require_exact_group_boundaries():
    x, y, f, g, b, c, d = tips()
    inside = branch(branch(branch(x, y), f), g)
    assert not review_groups(branch(c, d, inside))
    assert not review_groups(branch(b, c, d, inside, leaf("F3", "F", "species_f")))
    assert not review_groups(branch(branch(b, c), branch(d, leaf("B2", "B", "other")), inside))
    assert not review_groups(branch(b, inside))


@pytest.mark.parametrize("unknown", ["NA", "n/a", "", None])
def test_missing_or_unassigned_group(unknown):
    x, y, f, g, b, c, d = tips()
    for tip in (f, g):
        tip["node_attrs"]["group"]["value"] = unknown
    assert not review_groups(branch(b, c, d, branch(branch(branch(x, y), f), g)))


def test_omit_incomplete_and_conflicting_labels():
    x, y, f, g, b, c, d = tips()
    tree = branch(b, c, d, branch(branch(branch(x, y), f), g))
    y["node_attrs"]["group"]["value"] = "F"
    assert not review_groups(tree)
    y["node_attrs"]["group"]["value"] = "B"
    c["name"] = "D1"
    assert not review_groups(tree)
    c["name"] = "C1"
    del c["node_attrs"]["species"]
    assert not review_groups(tree)
    assert not review_groups({})
    assert not review_groups(None)


def test_single_accession_and_deep_tree():
    _, y, f, g, b, c, d = tips()
    for i in range(1200):
        c = branch(c, leaf("C" + str(i+2), "C", "species_c"))
    result = review_groups(branch(b, c, d, branch(branch(y, f), g)))
    assert result == [
        dict(species="species_x", group="B", neighbour="F", accessions=["X1"],
             representatives=["X1"], support=None, surrounding=2)
    ]
