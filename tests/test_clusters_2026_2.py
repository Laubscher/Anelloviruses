"""Offline cluster trials on synthetic equal-length records."""
import csv
import gzip
import json
from pathlib import Path

import pytest

from scanellome_db.screening import clusters
from scanellome_db.screening.identity import IdentityMatrix


def _seq(n):
    return "ATG" + "CAG" * n + "CAA" * (98 - n) + "TAA"


@pytest.fixture
def snapshot(monkeypatch, tmp_path):
    rows, reps, members = [], [], {}
    for key, n, species, group, rep in (
        ("A", 0, "s", "G", "A"),
        ("B", 30, "s", "G", "A"),
        ("C", 60, "s", "G", "A"),
        ("D", 60, "t", "G", "D"),
        ("E", 0, "s", "G", "E"),
        ("F", 1, "s", "K", "F"),
    ):
        seq = _seq(n)
        header = (f">{key},GENUS=Betatorquevirus,GROUP={group},SPECIES={species},"
                  f"GENOTYPE=n/a,HOST=n/a,ICTV=True\n{seq}\n")
        rows.append(header)
        if key == rep:
            reps.append(header)
        members[key] = dict(status="eligible", sequence_sha256=clusters.sha(seq.encode()),
                            representative=rep)
    files = {
        "tree_snapshot.json": b"{}",
        "representatives.fasta": "".join(reps).encode(),
        "all_sequences.fasta": "".join(rows).encode(),
        "members.json": json.dumps(members).encode(),
    }
    bundle = dict(files=files, state=dict(genus="Betatorquevirus", generation=1), state_sha256="x")
    monkeypatch.setattr(clusters, "load_candidate", lambda root, genus: bundle)
    return ["--repo", str(tmp_path), "--genus", "beta", "--group", "G"], files


def test_read_only_estimates_and_budget(snapshot, capsys, tmp_path):
    args, _ = snapshot
    clusters.main(args)
    result = json.loads(capsys.readouterr().out)
    assert result["estimate_only"] and result["records"] == 5 and result["pairs"] == 10
    clusters.main(args + ["--scope", "representatives"])
    assert json.loads(capsys.readouterr().out)["pairs"] == 3
    for extra in (["--run"], ["--run", "--identity", "NaN"], ["--run", "--identity", "0"],
                  ["--run", "--identity", "101"], ["--group", "NA"],
                  ["--run", "--identity", "90", "--max-pairs", "9"]):
        with pytest.raises(SystemExit):
            clusters.main(args + extra)
    assert not list(tmp_path.iterdir())


def test_protected_links_direct_cover_and_cache(snapshot, capsys):
    pytest.importorskip("parasail")
    args, files = snapshot
    original = files.copy()
    clusters.main(args + ["--run", "--identity", "90"])
    result = json.loads(capsys.readouterr().out)
    assert result["current_direct"] == 4 and result["proposed_direct"] == 5
    assert result["added_representatives"] == ["C"]
    assert result["changed_links"] == 1
    assert result["cross_species_pairs"] == 2
    assert result["protected_overlaps"] == 1
    out = Path(result["output"])
    with (out / "assignments.tsv").open() as stream:
        links = {row["accession"]: row["proposed"] for row in csv.DictReader(stream, delimiter="\t")}
    # A-B and B-C meet 90%, A-C does not. B keeps the tied old link.
    assert links == {"A": "A", "B": "A", "C": "C", "D": "D", "E": "E"}
    with gzip.open(out / "pairs.tsv.gz", "rt") as stream:
        assert len(list(csv.DictReader(stream, delimiter="\t"))) == 10
    assert (out / "conflicts.tsv").read_text().count("different_species") == 2
    clusters.main(args + ["--run", "--identity", "90.000001"])
    second = json.loads(capsys.readouterr().out)
    assert second["cache_hits"] == 10 and second["cache_writes"] == 0
    assert second["added_representatives"] == ["B", "C"]
    assert second["output"] != result["output"] and out.is_dir()
    assert files == original


def test_snapshot_mismatch_and_cross_species_links_are_rejected(snapshot, capsys):
    args, files = snapshot
    for field, value, message in (("representative", "D", "representative link"),
                                  ("sequence_sha256", "bad", "candidate metadata")):
        members = json.loads(files["members.json"])
        members["B"][field] = value
        files["members.json"] = json.dumps(members).encode()
        with pytest.raises(SystemExit):
            clusters.main(args)
        assert message in capsys.readouterr().err


def test_interruption_retains_only_completed_checkpoints(tmp_path):
    pytest.importorskip("parasail")
    path = tmp_path / "identity.sqlite3"
    with pytest.raises(KeyboardInterrupt):
        with IdentityMatrix(path) as matrix:
            matrix.compare(_seq(1), _seq(2))
            matrix.checkpoint()
            matrix.compare(_seq(1), _seq(3))
            raise KeyboardInterrupt
    with IdentityMatrix(path) as matrix:
        matrix.compare(_seq(1), _seq(2))
        matrix.compare(_seq(1), _seq(3))
        assert matrix.hits == matrix.misses == 1


def test_greedy_cover_adds_center_and_keeps_old_links(snapshot, capsys):
    pytest.importorskip("parasail")
    args, files = snapshot
    # Move both representatives farther from B and C than B and C are from each other.
    for name in ("representatives.fasta", "all_sequences.fasta"):
        files[name] = files[name].replace(_seq(0).encode(), _seq(96).encode())
    members = json.loads(files["members.json"])
    for key in ("A", "E"):
        members[key]["sequence_sha256"] = clusters.sha(_seq(96).encode())
    files["members.json"] = json.dumps(members).encode()
    clusters.main(args + ["--run", "--identity", "90"])
    result = json.loads(capsys.readouterr().out)
    assert result["added_representatives"] == ["B"]
    assert result["changed_links"] == 2
    with (Path(result["output"]) / "assignments.tsv").open() as stream:
        links = {r["accession"]: r["proposed"] for r in csv.DictReader(stream, delimiter="\t")}
    assert links == {"A": "A", "B": "B", "C": "B", "D": "D", "E": "E"}


def test_incomplete_group_and_redirected_cache_are_refused(snapshot, tmp_path, capsys):
    args, files = snapshot
    (tmp_path / "protected").mkdir()
    (tmp_path / "work").symlink_to(tmp_path / "protected")
    with pytest.raises(SystemExit):
        clusters.main(args + ["--run", "--identity", "90"])
    assert "symbolic link" in capsys.readouterr().err
    assert not list((tmp_path / "protected").iterdir())
    members = json.loads(files["members.json"])
    members["missing"] = members["B"]
    files["members.json"] = json.dumps(members).encode()
    with pytest.raises(SystemExit):
        clusters.main(args)
    assert "Missing eligible member" in capsys.readouterr().err
