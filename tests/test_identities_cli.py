"""Local, read-only inspection of a synthetic measured-pair store."""

import csv
from hashlib import sha256

import pytest

from scanellome_db import align, identities
from scanellome_db.config import GENERA
from scanellome_db.core import digest


A, B, C, D = ("AA123450", "AA123451", "AA123452", "sample.1")
SPECIES = "Betatorquevirus_homini1"


def pair(a, b, m, n, ga="A", gb="A", sa=SPECIES, sb=SPECIES, status="verified"):
    return (a, b, ga, gb, sa, sb, "representative" if a == A else "member", "member",
            str(m), str(n), f"{100 * m / n:.6f}", sha256(a.encode()).hexdigest(),
            sha256(b.encode()).hexdigest(), status)


@pytest.fixture
def store(tmp_path, monkeypatch):
    root = tmp_path / "read only"
    genus = GENERA["beta"]
    state = root / "candidates" / genus / "state.json"
    state.parent.mkdir(parents=True)
    state.write_text("{}")
    index = dict(genus=genus, target_version="2026.2", state_sha256=digest(state),
                 method=dict(align.METHOD), method_sha256="1" * 64, pair_count=3)
    rows = [pair(A, B, 1, 2), pair(B, C, 9, 10, sb=SPECIES + "0"),
            pair(B, D, 0, 3, gb="B", sb=SPECIES + "2", status="incomplete_panel")]

    def read_index(repo, name):
        assert repo == root and name == index["genus"]
        return index

    def iter_rows(repo, name, supplied):
        assert supplied is read_index(repo, name)
        yield from rows

    monkeypatch.setattr(identities.identity_store, "read_index", read_index)
    monkeypatch.setattr(identities.identity_store, "iter_rows", iter_rows)

    def run(*extra, alias="beta"):
        identities.main(["--repo", str(root), "--genus", alias, *map(str, extra)])

    return run, index, rows, state


def test_query_both_directions_and_export(store, tmp_path, capsys):
    run, _, rows, state = store
    run("--accession", B)
    output = capsys.readouterr().out
    assert "Betatorquevirus 2026.2 (current)" in output
    assert "3 of 3 stored" in output and "verified=2  incomplete_panel=1" in output
    assert "Minimum: 0.000000% (0/3)" in output and "Maximum: 90.000000% (9/10)" in output
    assert "Unweighted mean: 46.666667% across 3 measured pairs" in output
    target = tmp_path / "output"
    run("--accession", B + ".2", "--accession", A, "--out", target, alias="ttmv")
    assert "1 of 3 stored" in capsys.readouterr().out
    with (target / "pairs.tsv").open() as stream:
        assert list(csv.reader(stream, delimiter="\t")) == [list(identities.identity_store.COLUMNS), list(rows[0])]
    assert (target / "index.html").is_file()
    assert state.read_text() == "{}"


def test_exact_filters_no_inference_or_missing_zero(store, tmp_path, capsys):
    run, *_ = store
    run("--group", "A")
    assert "2 of 3 stored" in capsys.readouterr().out
    run("--species", SPECIES, "--group", "A")
    assert "1 of 3 stored" in capsys.readouterr().out
    run("--accession", D)
    assert "1 of 3 stored" in capsys.readouterr().out
    target = tmp_path / "no-hit"
    run("--accession", A, "--accession", C, "--out", target)
    text = capsys.readouterr().out
    assert "No matching measurement" in text and "%" not in text
    assert len((target / "pairs.tsv").read_text().splitlines()) == 1
    assert (target / "index.html").is_file()


def test_alpha_aliases_and_limited_preview(store, capsys):
    run, index, rows, state = store
    index["genus"] = GENERA["alpha"]
    state.parent.rename(state.parent.with_name(index["genus"]))
    rows[:] = [pair(A, f"AB{i:06}", 1, 2, "1", "1") for i in range(10)]
    index["pair_count"] = len(rows)
    for group in ("A", "1"):
        run("--group", group, alias="alpha")
        text = capsys.readouterr().out
        assert "Showing 5 of 10" in text and text.count("AB00000") == 5


@pytest.mark.parametrize("fault", ["method", "state", "missing"])
def test_stale_requires_opt_in_and_marks_export(store, tmp_path, capsys, fault):
    run, index, _, state = store
    if fault == "method":
        index["method"]["revision"] = "older"
    elif fault == "state":
        state.write_text('{"generation":2}')
    else:
        state.unlink()
    target = tmp_path / "stale"
    with pytest.raises(SystemExit):
        run("--out", target)
    assert "--allow-stale" in capsys.readouterr().err and not target.exists()
    run("--allow-stale", "--out", target)
    result = capsys.readouterr()
    assert "stale" in result.err and "(stale)" in result.out
    assert '"stale":true' in (target / "index.html").read_text()


def test_invalid_options_and_protected_output(store, tmp_path):
    run, _, _, state = store
    root = state.parents[2]
    directory = tmp_path / "exists"
    directory.mkdir()
    link = tmp_path / "symlink"
    link.symlink_to(directory, target_is_directory=True)
    for target in (directory, link / "child", root / "candidates/export", root / "identities/export"):
        with pytest.raises(SystemExit):
            run("--out", target)
    assert not list(directory.iterdir())
    with pytest.raises(SystemExit):
        run("--accession", A, "--accession", A + ".1")
    with pytest.raises(SystemExit):
        run("--accession", A, "--accession", B, "--accession", C)
    with pytest.raises(SystemExit):
        run(alias="primates")


@pytest.mark.parametrize("fault", ["state", "truncated"])
def test_late_failure_leaves_no_partial_export(store, monkeypatch, tmp_path, capsys, fault):
    run, _, rows, state = store

    def interrupted(*args):
        yield rows[0]
        if fault == "state":
            yield from rows[1:]
            state.write_text("changed")

    monkeypatch.setattr(identities.identity_store, "iter_rows", interrupted)
    with pytest.raises(SystemExit):
        run("--accession", A, "--accession", B, "--out", tmp_path / "dest")
    assert not (tmp_path / "dest").exists() and not list(tmp_path.glob(".identity-export-*"))
    assert "(current)" not in capsys.readouterr().out
