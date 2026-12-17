"""Candidate trees retain proposed records and never change biological inputs."""

import hashlib
import json
import random
import shutil
from pathlib import Path

import pytest

from scanellome_db.config import source_fingerprint
from scanellome_db.core import write_fasta
from scanellome_db.registry import Entry, encode, migrate_bytes, parse
from scanellome_db.visualization import candidate
from scanellome_db.visualization.collect import TreeInputError


@pytest.fixture
def export(repo, tmp_path):
    folder = tmp_path / "candidate export"
    folder.mkdir()
    rng = random.Random(17)
    codons = ("GCT", "CAA", "GTT", "CGT", "TGT", "GAA", "AAA", "CCT")
    base = [rng.choice(codons) for _ in range(180)]
    rows = []
    for i, group in enumerate(("1", "3c", "1", "3c"), 1):
        seq = base.copy()
        for position in range(i, 180, 13 + i):
            seq[position] = codons[(codons.index(seq[position]) + i) % len(codons)]
        species = "Unclassified-TTV-001F" if i == 2 else f"Alphatorquevirus_homin{i}"
        header = f"XY12345{i},GENUS=Alphatorquevirus,GROUP={group},SPECIES={species},GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=False"
        rows.append((header, "ATG" + "".join(seq) + "TAA"))
    write_fasta(folder / "representatives.preview.fasta", rows)
    manifest = dict(
        schema="scanellome-representatives-v1", genus="Alphatorquevirus", version="2026.1.rc2", preview=True,
        source_sha256=source_fingerprint(repo.src), metadata_sha256=repo.metadata_fingerprint(),
        summary=dict(genus="Alphatorquevirus", final_representatives=4),
    )
    (folder / "run.json").write_text(json.dumps(manifest))
    (folder / "summary.tsv").write_text("genus\tfinal_representatives\nAlphatorquevirus\t4\n")
    return folder


def snapshot(folder):
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in folder.rglob("*") if p.is_file()}


def fake_tools(monkeypatch):
    monkeypatch.setattr(candidate, "tool_version", lambda _: "test")
    def run(folder, threads, *, translation="strict"):
        from Bio import SeqIO
        from scanellome_db.visualization.protein import translate_orf1
        rows = {r.id: str(r.seq) for r in SeqIO.parse(folder / "input.fa", "fasta")}
        names = sorted(rows)
        (folder / "tree.nwk").write_text(f"(({names[0]}:1,{names[1]}:1):1,({names[2]}:1,{names[3]}:1):1);")
        (folder / "tree.log").write_text("Bad splits: 0/2\nUnique: 4/4\n")
        (folder / "align.log").write_text("Strategy: Test\n")
        write_fasta(folder / "aligned-aa.fasta", [(k, translate_orf1(v, k)) for k, v in rows.items()])
        write_fasta(folder / "aligned-codons.fasta", [(k, v[:-3]) for k, v in rows.items()])
    monkeypatch.setattr(candidate, "run_tree", run)
    return run


def test_candidate_inspection_preserves_candidate_groups_and_species(repo, export):
    before = snapshot(export), snapshot(repo.root)
    report, (fasta, metadata, stats, annotations) = candidate._inspect(repo.root, export)
    assert report["ready"] and report["issues"] == report["warnings"] == []
    assert report["groups"] == {"A": 2, "F": 2}
    assert report["version"] == "2026.1.rc2"
    assert stats["n"] == stats["r"] == 4
    assert metadata["XY123452"]["species"] == "Unclassified-TTV-001F"
    assert annotations["XY123452"]["GROUP"] == "3c"
    assert fasta.count(b">") == 4
    assert candidate.inspect_candidate(repo.root, export) == report
    assert before == (snapshot(export), snapshot(repo.root))


def test_candidate_collects_every_blocker_and_saves_report_without_tools(repo, export, tmp_path, monkeypatch):
    file = export / "representatives.preview.fasta"
    content = file.read_text().splitlines()
    content[1], content[3], content[5] = "ATGTARTAA", "ATGNNNTAA", "ACGCAATAA"
    content[6] = content[6].replace("XY123454", "XY123451")
    file.write_text("\n".join(content) + "\n")
    before = snapshot(export), snapshot(repo.root)
    monkeypatch.setattr(candidate, "tool_version", lambda *_: pytest.fail("Tools ran before validation"))
    out = tmp_path / "blocked"
    with pytest.raises(TreeInputError) as raised:
        candidate.build_candidate(repo.root, export, out, alignment="protein")
    assert {i["code"] for i in raised.value.report["issues"]} >= {"orf1_translation", "orf1_ambiguity", "orf1_boundaries", "duplicate_accession", "candidate_count"}
    assert (out / "inputs.json").is_file() and (out / "provenance.json").is_file()
    assert not (out / "tree.json").exists()
    assert before == (snapshot(export), snapshot(repo.root))


def test_export_kind_and_summary_are_checked(repo, export):
    path = export / "run.json"
    manifest = json.loads(path.read_text())
    manifest["schema"] = "scanellome-review-v1"
    manifest["summary"]["final_representatives"] = 9
    path.write_text(json.dumps(manifest))
    report = candidate.inspect_candidate(repo.root, export)
    assert not report["ready"]
    assert {i["code"] for i in report["issues"]} >= {"invalid_manifest", "invalid_summary", "candidate_count"}


def test_curation_and_stale_snapshot_diagnostics_never_filter_records(repo, export):
    registry = parse(migrate_bytes(repo.root))
    registry["XY123451"] = Entry("excluded", "patent", False, True, "test")
    registry["XY123452"] = Entry("review", "manual_review", False, True, "test")
    registry["XY123453"] = Entry("deferred", "recombination", False, True, "test")
    (repo.src / "accessions.tsv").write_bytes(encode(registry))
    report, (fasta, *_rest) = candidate._inspect(repo.root, export)
    assert not report["ready"] and fasta.count(b">") == 4
    assert {i["code"] for i in report["issues"]} == {"curation_excluded"}
    assert {i["code"] for i in report["warnings"]} >= {"curation_review", "curation_deferred", "stale_source"}


def test_candidate_build_has_provisional_provenance_and_preserves_sequences(repo, export, tmp_path, monkeypatch):
    fake_tools(monkeypatch)
    before = snapshot(export), snapshot(repo.root)
    out = tmp_path / "tree"
    result = candidate.build_candidate(repo.root, export, out)
    assert {k: v for k, v in result["preview"].items() if k != "warnings"} == dict(label=candidate.LABEL, input_kind="candidate_representatives", candidates=4, references=0, source_label=export.name)
    assert result["n"] == result["r"] == 4
    assert result["proposed_metadata"]["XY123452"]["SPECIES"] == "Unclassified-TTV-001F"
    assert result["provenance"]["fasta"] == "representatives.preview.fasta"
    assert result["revision"] is None
    assert "github.com" not in result["json"]["meta"]["description"]
    assert json.loads((out / "tree.json").read_text()) == result
    assert (out / "tree.nwk").read_text() == result["newick"]
    assert json.loads((out / "inputs.json").read_text())["tree_status"] == "built"
    assert before == (snapshot(export), snapshot(repo.root))


def test_input_mutation_blocks_tree_output(repo, export, tmp_path, monkeypatch):
    run = fake_tools(monkeypatch)
    def changed(folder, threads, *, translation="strict"):
        run(folder, threads, translation=translation)
        with (export / "representatives.preview.fasta").open("a") as stream:
            stream.write("\n")
    monkeypatch.setattr(candidate, "run_tree", changed)
    out = tmp_path / "changed"
    with pytest.raises(TreeInputError, match="inputs_changed"):
        candidate.build_candidate(repo.root, export, out)
    assert not (out / "tree.json").exists() and not (out / "tree.nwk").exists()
    assert json.loads((out / "inputs.json").read_text())["tree_status"] == "blocked"


def test_no_implicit_nucleotide_fallback(repo, export, tmp_path):
    with pytest.raises(ValueError, match="protein or protein-x"):
        candidate.build_candidate(repo.root, export, tmp_path / "unsupported", alignment="nucleotide")


@pytest.mark.parametrize("count", [2, 4])
def test_real_tools_build_candidate_tree(repo, export, tmp_path, count):
    if not shutil.which("mafft") or not shutil.which("FastTree"):
        pytest.skip("MAFFT/FastTree unavailable")
    path = export / "representatives.preview.fasta"
    path.write_text("\n".join(path.read_text().splitlines()[:count * 2]) + "\n")
    manifest = json.loads((export / "run.json").read_text())
    manifest["summary"]["final_representatives"] = count
    (export / "run.json").write_text(json.dumps(manifest))
    (export / "summary.tsv").write_text(f"genus\tfinal_representatives\nAlphatorquevirus\t{count}\n")
    result = candidate.build_candidate(repo.root, export, tmp_path / "real", threads=2)
    assert result["n"] == result["r"] == count
    assert result["groups"] == {"A": count // 2, "F": count // 2}
    assert set(result["fasta"]) == {"aa", "codons"}
    assert result["aligner"] != "test"


def test_reviewed_release_export_uses_representatives_and_ignores_all(repo, export):
    path = export / "run.json"
    manifest = json.loads(path.read_text())
    manifest["preview"] = False
    manifest["summary"]["status"] = "review_only"
    path.write_text(json.dumps(manifest))
    (export / "representatives.preview.fasta").rename(export / "Alphatorquevirus_2026.1.rc2.fasta")
    (export / "Alphatorquevirus_ALL_2026.1.rc2.fasta").write_text(">XY000000\nNOT_AN_ORF\n")
    report = candidate.inspect_candidate(repo.root, export)
    assert report["ready"] and report["counts"]["sequences"] == 4
    assert report["provenance"]["fasta"] == "Alphatorquevirus_2026.1.rc2.fasta"
    assert not any("_ALL_" in path for path in report["provenance"]["files"])


@pytest.mark.parametrize("sequence,peptide,coding,codes", [
    ("ATGGCBTAR", "MA", "ATGGCB", {"terminal_stop_removed"}),
    ("ACGTGYTAA", "TC", "ACGTGY", {"noncanonical_start", "terminal_stop_removed"}),
    ("ATGTGRTAN", "MXX", "ATGTGRTAN", {"ambiguous_codon", "missing_terminal_stop"}),
    ("ATGTARTAA", "MX", "ATGTAR", {"internal_stop_masked", "terminal_stop_removed"}),
    ("ATGRAYSARTAA", "MXX", "ATGRAYSAR", {"ambiguous_codon", "terminal_stop_removed"}),
])
def test_preview_translation_keeps_original_frame_and_codons(sequence, peptide, coding, codes):
    from scanellome_db.visualization.protein import translate_preview
    aa, dna, diagnostics = translate_preview(sequence, "XY123451")
    assert (aa, dna) == (peptide, coding)
    assert {d["code"] for d in diagnostics} == codes
    for row in diagnostics:
        assert sequence[row["nt_start"] - 1:row["nt_end"]] == row["codon"]
        assert row["nt_start"] == row["position"] * 3 - 2


@pytest.mark.parametrize("sequence,code", [("", "orf1_alphabet"), ("ATG---TAA", "orf1_alphabet"), ("ATGUUUTAA", "orf1_alphabet"), ("ATGCATAA", "orf1_frame")])
def test_preview_never_repairs_invalid_alphabet_or_frame(sequence, code):
    from scanellome_db.visualization.protein import ORF1Error, translate_preview
    with pytest.raises(ORF1Error) as error:
        translate_preview(sequence, "XY123451")
    assert error.value.code == code


def test_preview_x_is_reported_but_strict_translation_still_blocks(repo, export):
    path = export / "representatives.preview.fasta"
    lines = path.read_text().splitlines()
    lines[1] = "ACGTARTGRTAA"
    path.write_text("\n".join(lines) + "\n")
    before = snapshot(export)
    report = candidate.inspect_candidate(repo.root, export)
    assert report["ready"]
    assert report["alignment"] == "protein-x"
    assert report["translation"]["counts"]["x_codons"] == 2
    assert report["translation"]["counts"]["internal_stops"] == 1
    assert report["translation"]["counts"]["noncanonical_starts"] == 1
    assert {row["code"] for row in report["warnings"]} >= {"internal_stop_masked", "ambiguous_codon", "noncanonical_start"}
    assert not candidate.inspect_candidate(repo.root, export, alignment="protein")["ready"]
    assert snapshot(export) == before


def test_real_protein_x_projection_preserves_iupac_and_nonstop_terminal(repo, export, tmp_path):
    if not shutil.which("mafft") or not shutil.which("FastTree"):
        pytest.skip("MAFFT/FastTree unavailable")
    from Bio import SeqIO
    from scanellome_db.visualization.protein import translate_preview
    path = export / "representatives.preview.fasta"
    rows = list(SeqIO.parse(path, "fasta"))
    for index, row in enumerate(rows):
        codons = [str(row.seq)[p:p + 3] for p in range(0, len(row.seq), 3)]
        if index == 0:
            codons[0], codons[10], codons[20] = "ACG", "TAR", "TGR"
        if index == 1:
            codons[10], codons[-1] = "GCN", "CAA"
        if index == 2:
            codons[12], codons[-1] = "NNN", "TRA"
        from Bio.Seq import Seq
        row.seq = Seq("".join(codons))
    SeqIO.write(rows, path, "fasta")
    before = snapshot(export), snapshot(repo.root)
    output = tmp_path / "x-preview"
    result = candidate.build_candidate(repo.root, export, output, threads=2)
    assert result["alignment"] == "protein-x"
    counts = result["translation"]["counts"]
    assert counts["x_codons"] == 3
    assert counts["internal_stops"] == 1
    assert counts["missing_terminal_stops"] == 1
    assert counts["terminal_stops_removed"] == 3
    assert any("not validation" in warning for warning in result["preview"]["warnings"])
    proteins = SeqIO.to_dict(SeqIO.parse(output / "aligned-aa.fasta", "fasta"))
    nucleotide = SeqIO.to_dict(SeqIO.parse(output / "aligned-codons.fasta", "fasta"))
    for row in rows:
        key = row.id.split(",")[0]
        peptide, coding, _ = translate_preview(row.seq, key)
        assert str(proteins[key].seq).replace("-", "") == peptide
        assert str(nucleotide[key].seq).replace("-", "") == coding
    assert before == (snapshot(export), snapshot(repo.root))


def test_tree_children_do_not_receive_github_tokens(tmp_path, monkeypatch):
    from types import SimpleNamespace
    from scanellome_db.visualization import trees
    monkeypatch.setenv("GH_TOKEN", "test-token")
    monkeypatch.setenv("GITHUB_TOKEN", "test-token-two")
    observed = []
    def align(folder, threads, env, *, translation="strict"):
        observed.append(env)
    def process(*args, **kwargs):
        observed.append(kwargs["env"])
        return SimpleNamespace(stdout="FastTree 2.1.11", stderr="")
    monkeypatch.setattr(trees, "align_proteins", align)
    monkeypatch.setattr(trees.subprocess, "run", process)
    trees.run_tree(tmp_path, 2, translation="protein-x")
    assert trees.tool_version(["FastTree", "-help"]) == "2.1.11"
    assert len(observed) == 3
    assert all("GH_TOKEN" not in env and "GITHUB_TOKEN" not in env for env in observed)
    assert observed[0]["OMP_NUM_THREADS"] == "2"
