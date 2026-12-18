"""All-sequence candidate trees preserve snapshot scope and representative identity."""

import hashlib
import json

import pytest

from scanellome_db.candidate_trees import build_previews
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.visualization import candidate
from scanellome_db.visualization.collect import TreeInputError
from scanellome_db.visualization.protein import translate_preview
from test_candidate_tree import export


def all_sequences(folder):
    rows = read_fasta(folder / "representatives.preview.fasta")
    extra = [(header.replace(key, replacement, 1), seq) for (header, seq), key, replacement in (
        (rows[0], "XY123451", "XZ123451"), (rows[1], "XY123452", "XZ123452"),
    )]
    write_fasta(folder / "candidate_sequences.fasta", rows + extra)
    manifest = json.loads((folder / "run.json").read_bytes())
    manifest["candidate_tree"] = dict(
        schema="scanellome-candidate-tree-snapshot-v1", fasta="candidate_sequences.fasta",
        sha256=hashlib.sha256((folder / "candidate_sequences.fasta").read_bytes()).hexdigest(),
        representatives=[header.split(",")[0] for header, _ in rows],
        published_representatives=["XY123451", "XY123452"], published_fasta_sha256="a" * 64,
        omitted_records=[], groups={"A": 3, "F": 3},
    )
    (folder / "run.json").write_text(json.dumps(manifest))
    return manifest


def tools(monkeypatch):
    monkeypatch.setattr(candidate, "tool_version", lambda _: "test")
    attempted = []

    def run(folder, threads, *, translation="strict"):
        rows = read_fasta(folder / "input.fa")
        attempted.append([key for key, _ in rows])
        tree = "(" + ",".join(key + ":1" for key, _ in rows) + ");"
        (folder / "tree.nwk").write_text(tree)
        (folder / "tree.log").write_text(f"Bad splits: 0/0\nUnique: {len(rows)}/{len(rows)}\n")
        (folder / "align.log").write_text("Strategy: Test\n")
        write_fasta(folder / "aligned-aa.fasta", [(key, translate_preview(seq, key)[0]) for key, seq in rows])
        write_fasta(folder / "aligned-codons.fasta", [(key, translate_preview(seq, key)[1]) for key, seq in rows])
    monkeypatch.setattr(candidate, "run_tree", run)
    return attempted


def tips(record):
    pending, result = [record["json"]["tree"]], {}
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
        else:
            result[node["name"]] = node["node_attrs"]
    return result


def test_sequence_snapshot_adds_nonrepresentatives_and_stable_new_stars(repo, export, tmp_path, monkeypatch):
    snapshot = all_sequences(export)["candidate_tree"]
    tools(monkeypatch)
    result = candidate.build_candidate(repo.root, export, tmp_path / "all")
    assert (result["n"], result["r"]) == (6, 4)
    assert result["preview"]["input_kind"] == "candidate_sequences"
    assert result["preview"]["new_representatives"] == 2
    assert result["provenance"]["candidate_tree"] == snapshot
    assert result["json"]["meta"]["scanellome"]["lifecycle"] == "candidate"
    assert {"key": "genotype", "title": "Genotype", "type": "categorical"} in result["json"]["meta"]["colorings"]
    rows = tips(result)
    assert rows["XY123451"]["candidate_status"]["value"] == "Published representative"
    assert rows["XY123453"]["candidate_status"]["value"] == "New candidate representative"
    assert rows["XZ123451"]["candidate_status"]["value"] == "Other accession"
    assert rows["XZ123451"]["representative"]["value"] == "Other accession"
    assert set(rows) == set(result["proposed_metadata"])


def test_group_tree_uses_only_group_sequences_with_full_snapshot_provenance(repo, export, tmp_path, monkeypatch):
    snapshot = all_sequences(export)["candidate_tree"]
    tools(monkeypatch)
    result = candidate.build_candidate(repo.root, export, tmp_path / "group", group="A")
    assert (result["n"], result["r"]) == (3, 2)
    assert result["groups"] == {"A": 3}
    assert result["name"] == "Alphatorquevirus"
    assert result["preview"]["group"] == result["provenance"]["group"] == "A"
    assert result["provenance"]["files"]["candidate_sequences.fasta"] == snapshot["sha256"]
    assert set(tips(result)) == {"XY123451", "XY123453", "XZ123451"}
    assert result["json"]["meta"]["display_defaults"]["color_by"] == "species"


def test_snapshot_checksum_cannot_be_changed_without_reexport(repo, export):
    all_sequences(export)
    with (export / "candidate_sequences.fasta").open("a") as stream:
        stream.write("\n")
    result = candidate.inspect_candidate(repo.root, export)
    assert not result["ready"]
    assert "snapshot_checksum" in {row["code"] for row in result["issues"]}


def test_omitted_protected_rep_does_not_block_remaining_sequences(repo, export, tmp_path, monkeypatch):
    manifest = all_sequences(export)
    rows = read_fasta(export / "representatives.preview.fasta")
    rows[-1] = (rows[-1][0], "ATG---TAA")
    write_fasta(export / "representatives.preview.fasta", rows)
    retained = [(header, seq) for header, seq in read_fasta(export / "candidate_sequences.fasta") if not header.startswith("XY123454,")]
    write_fasta(export / "candidate_sequences.fasta", retained)
    snapshot = manifest["candidate_tree"]
    snapshot["groups"] = {"A": 3, "F": 2}
    snapshot["omitted_records"] = [{"accession": "XY123454", "reason": "orf1_alphabet", "detail": "Invalid alphabet"}]
    snapshot["sha256"] = hashlib.sha256((export / "candidate_sequences.fasta").read_bytes()).hexdigest()
    (export / "run.json").write_text(json.dumps(manifest))
    tools(monkeypatch)
    result = candidate.build_candidate(repo.root, export, tmp_path / "group", group="F")
    assert (result["n"], result["r"]) == (2, 1)
    assert "XY123454" not in tips(result)
    assert result["provenance"]["candidate_tree"]["omitted_records"] == snapshot["omitted_records"]


def test_group_build_failure_does_not_prevent_other_group(repo, export, tmp_path, monkeypatch):
    all_sequences(export)
    attempted = tools(monkeypatch)
    run = candidate.run_tree

    def fail_one(folder, threads, **options):
        if b"XY123451" in (folder / "input.fa").read_bytes():
            raise RuntimeError("Group A tool failure")
        return run(folder, threads, **options)
    monkeypatch.setattr(candidate, "run_tree", fail_one)
    monkeypatch.setattr("scanellome_db.visualization.render_pages.render_preview", lambda record, **kwargs: "preview")
    out = tmp_path / "previews"
    with pytest.raises(RuntimeError, match="Some candidate trees"):
        build_previews(repo, export, out)
    summary = json.loads((out / "summary.json").read_bytes())
    assert [(item["group"], item["status"]) for item in summary["exports"]] == [("A", "failed"), ("F", "ready")]
    assert len(attempted) == 1 and set(attempted[0]) == {"XY123452", "XY123454", "XZ123452"}
    assert (out / "Alphatorquevirus_2026.1.rc2/group-F/preview.html").is_file()
    assert not (out / "Alphatorquevirus_2026.1.rc2/tree.json").exists()


def test_unknown_or_legacy_group_selection_is_rejected(repo, export):
    with pytest.raises(ValueError, match="Invalid candidate group"):
        candidate.inspect_candidate(repo.root, export, group="../A")
    assert not candidate.inspect_candidate(repo.root, export, group="A")["ready"]


def test_singleton_group_is_unavailable_without_failing_ready_groups(repo, export, tmp_path, monkeypatch):
    manifest = all_sequences(export)
    retained = [(header, seq) for header, seq in read_fasta(export / "candidate_sequences.fasta") if not header.startswith(("XY123454,", "XZ123452,"))]
    write_fasta(export / "candidate_sequences.fasta", retained)
    snapshot = manifest["candidate_tree"]
    snapshot["groups"] = {"A": 3, "F": 1}
    snapshot["omitted_records"] = [{"accession": "XY123454", "reason": "orf1_frame", "detail": "Invalid frame"}]
    snapshot["sha256"] = hashlib.sha256((export / "candidate_sequences.fasta").read_bytes()).hexdigest()
    (export / "run.json").write_text(json.dumps(manifest))
    attempted = tools(monkeypatch)
    monkeypatch.setattr("scanellome_db.visualization.render_pages.render_preview", lambda record, **kwargs: "preview")
    result = build_previews(repo, export, tmp_path / "singletons")
    assert result["status"] == "ready"
    assert [(item["group"], item["status"]) for item in result["exports"]] == [("A", "ready"), ("F", "unavailable")]
    assert len(attempted) == 1


def test_group_without_representatives_can_still_be_viewed(repo, export, tmp_path, monkeypatch):
    manifest = all_sequences(export)
    retained = [(header, seq) for header, seq in read_fasta(export / "candidate_sequences.fasta") if not header.startswith(("XY123452,", "XY123454,"))]
    retained.append((retained[-1][0].replace("XZ123452", "XZ123453"), retained[-1][1]))
    write_fasta(export / "candidate_sequences.fasta", retained)
    snapshot = manifest["candidate_tree"]
    snapshot["groups"] = {"A": 3, "F": 2}
    snapshot["omitted_records"] = [{"accession": key, "reason": "orf1_frame", "detail": "Invalid frame"} for key in ("XY123452", "XY123454")]
    snapshot["sha256"] = hashlib.sha256((export / "candidate_sequences.fasta").read_bytes()).hexdigest()
    (export / "run.json").write_text(json.dumps(manifest))
    tools(monkeypatch)
    record = candidate.build_candidate(repo.root, export, tmp_path / "no-representatives", group="F")
    assert (record["n"], record["r"]) == (2, 0)
    assert {row["candidate_status"]["value"] for row in tips(record).values()} == {"Other accession"}


def test_real_tools_build_group_snapshot(repo, export, tmp_path):
    import shutil
    if not shutil.which("mafft") or not shutil.which("FastTree"):
        pytest.skip("MAFFT/FastTree unavailable")
    all_sequences(export)
    record = candidate.build_candidate(repo.root, export, tmp_path / "actual-group", group="A", threads=2)
    assert (record["n"], record["r"]) == (3, 2)
    assert set(tips(record)) == {"XY123451", "XY123453", "XZ123451"}
    assert record["aligner"] != "test"
