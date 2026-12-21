"""Release tree checks, representative reconciliation and exports."""

import base64
import gzip
import json
import random
import shutil
from copy import deepcopy

import pytest
from Bio.Data.CodonTable import standard_dna_table

from scanellome_db.core import write_fasta
from scanellome_db.publication import read_fasta
from scanellome_db.visualization.collect import inspect_genus, read_genus
from scanellome_db.visualization.protein import ORF1Error, translate_public
from scanellome_db.visualization.publish import payload, validate_release
from scanellome_db.visualization.render_pages import render
from scanellome_db.visualization.trees import build


GENUS = "Alphatorquevirus"
VERSION = "2025.3"
REV = "a" * 40


def test_public_translation_preserves_acg_iupac_and_ambiguity():
    assert translate_public("ACGGCNNNNTAA", "AC1") == ("TAX", "ACGGCNNNN")
    assert translate_public("ATGTGRTAR", "AC2") == ("MX", "ATGTGR")


@pytest.mark.parametrize("seq", ["ATGTARTAA", "ATGTAGTGA", "ACGTAATAA", "ACGCAAT",
                                 "ATGCAA", "GTGAAATGA", "ACGXXXTGA", "ATG---TAA"])
def test_uncertain_residues_do_not_hide_definite_errors(seq):
    with pytest.raises(ORF1Error):
        translate_public(seq, "AC1")


@pytest.fixture
def partial(repo):
    path = repo.fasta / f"{GENUS}_{VERSION}.fasta"
    original = path.read_text()
    folder = repo.src / f"db_{GENUS}-A/{GENUS}-hominid1"
    # The all-glutamine boilerplate fixture is unsuitable for estimating
    # empirical amino-acid frequencies. Include varied, informative columns.
    randomizer = random.Random(8989)
    codes = sorted(standard_dna_table.forward_table)
    base = randomizer.choices(codes, k=180)
    other = randomizer.choices(codes, k=180)

    def tail(key):
        columns = base.copy()
        if key in {"XY100002", "XY100003"}:
            columns[::6] = other[::6]
        for i in randomizer.sample(range(len(columns)), 12):
            columns[i] = randomizer.choice(codes)
        return "".join(columns) + "TAA"

    header = original.splitlines()[0]
    sequence = "ATGAAACCCGGG" + tail("AC000000")
    write_fasta(folder / "AC000000.fasta", [("AC000000", sequence)])
    write_fasta(path, [(header.removeprefix(">"), sequence)])
    suffix = {f"XY10000{i}": tail(f"XY10000{i}") for i in range(1, 8)}
    for key, start in [
        ("XY100001", "ACGNNNCCACAA"), ("XY100002", "ATGGCACCATTC"),
        ("XY100003", "ATGCCAGCTTTT"), ("XY100004", "ATGTAAGCTTTT"),
        ("XY100005", "ATGCCATTTCCC"), ("XY100006", "ATGCC"),
    ]:
        write_fasta(folder / f"{key}.fasta", [(key, start + suffix[key])])
    with path.open("a") as out:
        for key, start in [
            ("XY100001", "ACGNNNCCACAA"), ("XY100004", "ATGTAAGCTTTT"),
            ("XY100005", "ATGAAATTTCCC"), ("XY100007", "ATGCCCAAAAAA"),
        ]:
            out.write(header.replace("AC000000", key) + "\n" + start + suffix[key] + "\n")
    return path


def test_one_bad_record_never_removes_its_valid_peers(repo, partial):
    report = inspect_genus(repo.root, GENUS, VERSION)
    assert report["ready"] and not report["counts"]["errors"]
    review = report["review"]
    assert review["acg_starts"] == review["with_x"] == 1
    assert review["database_files"] == 7 and review["omitted_files"] == 3
    assert review["omitted_representatives"] == ["XY100004", "XY100005", "XY100007"]
    assert {r["code"] for r in review["exclusions"]} == {
        "orf1_translation", "orf1_frame", "missing_representative", "representative_sequence"
    }
    _, meta, stats = read_genus(repo.root, GENUS, VERSION)
    assert set(meta) == {"AC000000", "XY100001", "XY100002", "XY100003"}
    assert stats["groups"] == {"A": 4}
    assert {k for k,v in meta.items() if v["representative"]} == {"AC000000", "XY100001"}


def test_omit_both_duplicate_records_and_keep_valid_peers(repo, partial):
    path = next(repo.src.glob("db_Alphatorquevirus-A/*/XY100002.fasta"))
    duplicate = path.parents[1] / "Alphatorquevirus-hominid2" / path.name
    duplicate.parent.mkdir()
    duplicate.write_bytes(path.read_bytes())
    _, meta, stats = read_genus(repo.root, GENUS, VERSION)
    assert "XY100002" not in meta and "XY100003" in meta
    assert stats["n"] == 3
    assert stats["review"]["omitted_files"] == 5


def test_filtered_tree_with_real_tools(repo, partial, tmp_path):
    if not shutil.which("mafft") or not (shutil.which("iqtree2") or shutil.which("iqtree")):
        pytest.skip("MAFFT/IQ-TREE 2 not installed")
    report = inspect_genus(repo.root, GENUS, VERSION)
    item = dict(genus=GENUS, version=VERSION, records=read_fasta(partial.read_bytes(), GENUS))
    output = tmp_path / "tree.json"
    build(repo.root, GENUS, VERSION, REV, output, threads=1)
    record = json.loads(output.read_text())
    validate_release(record, item, REV, report)
    assert "fasttree" not in record
    assert record["iqtree"]["translation"] == "public"
    assert record["iqtree"]["ufboot"] == record["iqtree"]["sh_alrt"] == 1000
    assert record["aa_newick"] and record["newick"]
    assert record["n"] == 4 and record["r"] == 2
    for label, prefix in [("aa", "TX"), ("codons", "ACGNNN")]:
        text = gzip.decompress(base64.b64decode(record["fasta"][label])).decode()
        rows = {r.splitlines()[0]: "".join(r.splitlines()[1:]).upper().replace("-", "") for r in text.strip().split(">")[1:]}
        assert set(rows) == {"AC000000", "XY100001", "XY100002", "XY100003"}
        assert rows["XY100001"].startswith(prefix)
    html = render(tmp_path, "tree", {GENUS.lower(): record}, GENUS.lower())
    assert payload(html)[GENUS.lower()] == record
    swapped = deepcopy(item)
    swapped["records"]["XY100002"] = swapped["records"].pop("XY100001")
    with pytest.raises(ValueError, match="Release does not match"):
        validate_release(record, swapped, REV, report)
    with pytest.raises(ValueError, match="Release does not match"):
        validate_release(record, item, REV, dict(report, tips_sha256="wrong"))
