"""Synthetic tests for offline ordering. No network or database writes."""

import csv
from hashlib import sha256
import json

import pytest

from scanellome_db.screening.preclassify import main
from scanellome_db.visualization.collect import canonical_fasta

pytest.importorskip("Bio.Phylo")

SEQS = {key: "ATG" + "CAG" * n + "TAA" for n, key in enumerate(("A1", "A2", "B1", "B2", "Q1"), 1)}
TAGS = {"A1": "A", "A2": "A", "B1": "B", "B2": "B"}
TREE = "((A1:1,A2:1)90/91:5,(B1:1,B2:1,Q1:1)93/98:5);"


def result(text=TREE):
    return dict(molecule="nt", scope="representatives", state_sha256="a" * 64, newick=text,
                input_sha256=sha256(canonical_fasta(SEQS)).hexdigest(),
                tree_sha256=sha256(text.encode()).hexdigest())


def run(tmp_path, capsys, tree, *extra, tags=TAGS, genus="beta"):
    fasta = tmp_path / "batch.fa"
    fasta.write_text("".join(f">{k},GROUP={tags.get(k, 'n/a')}\n{s}\n" for k, s in SEQS.items()))
    path = tmp_path / "tree.json"
    if tree is not None:
        path.write_text(json.dumps(tree))
    out = tmp_path / "new" / "order.tsv"
    main(["--genus", genus, "--tree", str(path), "--fasta", str(fasta), "--out", str(out), *extra])
    with out.open() as handle:
        rows = {r["accession"]: r for r in csv.DictReader(handle, delimiter="\t")}
    return rows, json.loads(capsys.readouterr().out)


def test_leave_one_out_and_unknown_query(tmp_path, capsys):
    saved = dict(state_sha256="a" * 64, results=[result(), result() | dict(molecule="aa")])
    rows, stats = run(tmp_path, capsys, saved)
    assert stats["queries"] == 5
    assert stats["guided_labelled"] == stats["correct_first"] == 4
    assert rows["Q1"] == dict(accession="Q1", known_group="", first_group="B",
                              search_order="B,A,NA", reason="patristic_distance")
    assert rows["A1"]["search_order"] == "A,B,NA"


def test_leave_one_out_does_not_reuse_its_own_group(tmp_path, capsys):
    tags = TAGS | {"A1": "3c", "A2": "3a", "B1": "3a", "B2": "3a"}
    rows, stats = run(tmp_path, capsys, result(), "--query", "A1", "--query", "X8",
                      tags=tags, genus="alpha")
    assert rows["A1"]["known_group"] == "F"
    assert rows["A1"]["reason"] == "missing_group"
    assert rows["X8"]["reason"] == "unplaced_query"
    assert all(row["search_order"] == "D,F,NA" for row in rows.values())
    assert stats["guided_labelled"] == stats["correct_first"] == 0


@pytest.mark.parametrize("tree,reason", [
    (None, "missing_tree"),
    ([], "invalid_tree"),
    (dict(results=[result(), result()]), "ambiguous_tree"),
    (dict(results=[result()], state_sha256="b" * 64), "stale_tree"),
    (result() | dict(molecule="aa"), "not_nucleotide"),
    (result() | dict(input_sha256="b" * 64), "stale_tree"),
    (result() | dict(scope="all"), "stale_tree"),
    (result() | dict(genus="Alphatorquevirus"), "stale_tree"),
    (result("(A1:1,B1:1,Q1:1);"), "invalid_tree"),
    (result(TREE[:-1]), "invalid_tree"),
    (result(TREE[:-1] + ":-1;"), "invalid_tree"),
    (result("(A1:1,A2:1,B1:1,B2:1,Q1:1);"), "tied_groups"),
])
def test_no_fallback_is_a_prediction(tmp_path, capsys, tree, reason):
    rows, stats = run(tmp_path, capsys, tree, "--query", "Q1")
    assert rows["Q1"]["search_order"] == "A,B,NA"
    assert rows["Q1"]["first_group"] == ""
    assert stats["reasons"] == {reason: 1}


def test_candidate_scope_digest_and_complete_group_inventory(tmp_path, monkeypatch):
    from scanellome_db.iq_candidate import Snapshot

    records = {k: (seq, dict(GROUP=TAGS.get(k, "n/a"))) for k, seq in SEQS.items()}
    snap = Snapshot("Betatorquevirus", "a" * 64, {}, records, set(SEQS))
    monkeypatch.setattr(Snapshot, "read", lambda repo, genus: snap)
    for group in ("A", "B", "NA"):
        (tmp_path / "src" / f"db_Betatorquevirus-{group}").mkdir(parents=True)
    path = tmp_path / "iq.json"
    row = result() | snap.provenance("representatives", "nt")
    for step, reason in enumerate(("patristic_distance", "stale_tree", "missing_group")):
        out = tmp_path / f"report-{step}.tsv"
        path.write_text(json.dumps(row | {"state_sha256": "b" * 64} if step == 1 else row))
        if step == 2:
            (tmp_path / "src" / "db_Betatorquevirus-E").mkdir()
        main(["--repo", str(tmp_path), "--tree", str(path), "--genus", "beta", "--out", str(out),
              "--query", "Q1"])
        assert out.read_text().splitlines()[1].endswith("\t" + reason)
    assert "A,B,E,NA" in out.read_text()


def test_cannot_replace_input_or_count_duplicate_versions(tmp_path):
    fasta = tmp_path / "batch.fa"
    args = ["--tree", str(tmp_path / "absent"), "--fasta", str(fasta), "--genus", "beta", "--out"]
    original = ">Q1.1,GROUP=A\nATGTAA\n>Q1.2,GROUP=B\nATGTAG\n"
    fasta.write_text(original)
    with pytest.raises(SystemExit):
        main(args + [str(tmp_path / "out.tsv")])
    assert not (tmp_path / "out.tsv").exists()
    single = original.split(">Q1.2")[0]
    fasta.write_text(single)
    with pytest.raises(SystemExit):
        main(args + [str(fasta)])
    assert fasta.read_text() == single
