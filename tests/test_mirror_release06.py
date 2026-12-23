"""A synthetic off-catalogue accession must never become a download."""

import json
from pathlib import Path
import subprocess
import sys

import pytest

from scanellome_db import candidate_actions, candidate_annotations, candidate_fasta
from scanellome_db import candidate_pages, candidate_state, mirror_catalog
from scanellome_db import publication, releases, representatives
from scanellome_db.visualization import collect


GENUS = "Betatorquevirus"
EXTERNAL = "ZZ765432"
ERROR = "External ICTV exemplar"


@pytest.fixture(autouse=True)
def catalogue(monkeypatch):
    rows = {EXTERNAL: ("Othernamedvirus", "Othernamedvirus example"),
            "AC000001": (GENUS, GENUS + " hominid1")}
    monkeypatch.setattr(mirror_catalog, "exemplars", lambda: rows)


def fasta(repo, name=EXTERNAL):
    raw = (repo.fasta / f"{GENUS}_2025.3.fasta").read_bytes()
    return raw.replace(b"AC000001", name.encode())


@pytest.mark.parametrize("strict", [True, False])
@pytest.mark.parametrize("name", [EXTERNAL, "zz765432.2", "TTMV9_ZZ765432.1"])
def test_genus_downloads_check_original_accessions_even_with_valid_tags(repo, strict, name):
    assert publication.read_fasta(fasta(repo, "AC000001"), GENUS, strict)
    with pytest.raises(ValueError, match=ERROR):
        publication.read_fasta(fasta(repo, name), GENUS, strict)


@pytest.mark.parametrize("explicit", [False, True])
def test_global_blocks_both_selected_and_default_files(repo, tmp_path, explicit):
    path = (tmp_path if explicit else repo.fasta) / f"{GENUS}_2026.2.fasta"
    path.write_bytes(fasta(repo))
    out = tmp_path / "global"
    with pytest.raises(ValueError, match=ERROR):
        releases.assemble_global(repo, out, release="2026.2", genera=[GENUS],
                                 inputs={GENUS: path} if explicit else None)
    assert not out.exists()


def test_source_outside_representatives_cannot_enter_all_or_the_public_tree(repo, tmp_path):
    source = repo.src / f"db_{GENUS}-A/{GENUS}-hominid1/{EXTERNAL}.fasta"
    source.write_text(f">{EXTERNAL}\nATGCAATAA\n")
    with pytest.raises(ValueError, match=ERROR):
        representatives.build_representatives(repo, GENUS, tmp_path / "out", release="2026.2",
                                              qc_only=True, accessions=[])
    assert not (tmp_path / "out").exists()
    with pytest.raises(collect.TreeInputError, match=ERROR):
        collect.read_genus(repo.root, GENUS, "2025.3")


def test_versioned_candidate_and_annotation_exports_check_both_downloads(repo, tmp_path):
    data = fasta(repo)
    state = dict(genus=GENUS, target_version="2026.2", representatives_sha256=candidate_state.sha(data))
    with pytest.raises(ValueError, match=ERROR):
        candidate_fasta.export_changes(GENUS, state, data, None, lambda name: None)
    bundle = dict(state=state, files={"representatives.fasta": fasta(repo, "AC000001"),
                                      "all_sequences.fasta": data})
    out = tmp_path / "export"
    with pytest.raises(ValueError, match=ERROR):
        candidate_annotations.export_snapshot(repo, GENUS, bundle, out)
    assert not list(out.glob("*.fasta"))


def test_review_downloads_with_digest_headers_are_checked_via_the_ledger(repo, monkeypatch):
    review, files = candidate_state.empty_review(GENUS), {}
    kwargs = dict(accession=EXTERNAL, sequence="ATGCAATAA", reasons=["no_hit"], origin="fixture")
    with pytest.raises(ValueError, match=ERROR):
        candidate_state.observe_review(review, files, **kwargs)
    assert not files and not review["records"]
    # Simulate a historical snapshot whose checksums were verified before the scope change.
    with monkeypatch.context() as context:
        context.setattr(mirror_catalog, "exemplars", lambda: {})
        candidate_state.observe_review(review, files, **kwargs)
    files, _ = candidate_state.snapshot_files(
        repo, GENUS, fasta(repo, "AC000001"), {}, review, files, version="2026.2",
        counts={"representatives": 1, "open_review": 1})
    state = dict(json.loads(files["state.json"]), base_commit="a" * 40)
    files["state.json"] = candidate_state.json_bytes(state)
    bundle = dict(state=state, files=files, state_sha256=candidate_state.sha(files["state.json"]))
    with pytest.raises(ValueError, match=ERROR):
        candidate_state.install_candidate(repo, GENUS, files, expected_state_hash=None)
    assert not (repo.root / "candidates" / GENUS).exists()
    with pytest.raises(ValueError, match=ERROR):
        candidate_pages.validate_state(GENUS, bundle)
    with pytest.raises(ValueError, match=ERROR):
        candidate_pages.render_review(GENUS, bundle)


@pytest.mark.parametrize("name", [
    f"src/db_{GENUS}-A/{GENUS}-hominid1/{EXTERNAL}.fasta",
    f"candidates/{GENUS}/representatives.fasta", f"candidates/{GENUS}/all_sequences.fasta",
    f"candidates/{GENUS}/review.json", "candidates/Unclassified/review.json",
])
def test_persistence_checks_the_actual_payload(repo, tmp_path, name, monkeypatch):
    monkeypatch.setattr(candidate_actions, "git", lambda *args: b"")
    path = tmp_path / "payload" / name
    path.parent.mkdir(parents=True)
    if name.endswith(".json"):
        path.write_text(json.dumps({"records": {"k": {"accession": EXTERNAL}}}))
    else:
        path.write_bytes(fasta(repo, "AC000001") + fasta(repo, EXTERNAL + ".3"))
    with pytest.raises(ValueError, match=ERROR):
        candidate_actions.check_delta(repo.root, "a" * 40, [name], tmp_path / "payload")


def test_prior_unclassified_trace_cannot_be_modified_or_reexported(repo, tmp_path, monkeypatch):
    prefix = "candidates/Unclassified/"
    name = prefix + "review.json"
    target = tmp_path / name
    target.parent.mkdir(parents=True)
    old_file = "sequences/" + "b" * 64 + ".fasta"
    old = {"old": dict(accession=EXTERNAL, sequence_file=old_file, status="open")}
    baseline = json.dumps(dict(records=old)).encode()

    def git(root, command, *args):
        assert root == repo.root
        if command == "ls-tree":
            assert args == ("a" * 40, "--", name)
            return b"100644 blob " + b"f" * 40
        assert command == "show" and args == ("a" * 40 + ":" + name,)
        return baseline

    monkeypatch.setattr(candidate_actions, "git", git)
    fresh = "sequences/" + "c" * 64 + ".fasta"
    rows = dict(old, new=dict(accession="AA123456", sequence_file=fresh))
    target.write_text(json.dumps(dict(records=rows)))
    (target.parent / "sequences").mkdir()
    for filename in (old_file, fresh):
        (target.parent / filename).write_text(f">{Path(filename).stem}\nACGT\n")
    changes = [name, prefix + fresh]
    candidate_actions.check_delta(repo.root, "a" * 40, changes, tmp_path)
    with pytest.raises(ValueError, match="Unreferenced"):
        candidate_actions.check_delta(repo.root, "a" * 40, [prefix + old_file], tmp_path)
    with pytest.raises(ValueError, match=ERROR):
        candidate_actions.check_delta(repo.root, "a" * 40, changes + [prefix + old_file], tmp_path)
    rows["old"]["status"] = "validated"
    target.write_text(json.dumps(dict(records=rows)))
    with pytest.raises(ValueError, match=ERROR):
        candidate_actions.check_delta(repo.root, "a" * 40, changes, tmp_path)


def test_release_and_persistence_guards_run_without_site_packages():
    script = """
from scanellome_db import candidate_actions, candidate_pages, publication, releases
from scanellome_db.candidate_fasta import check_fasta_scope
check_fasta_scope(b'>XX123456\\nACGT\\n')
"""
    subprocess.run([sys.executable, "-B", "-E", "-S", "-c", script],
                   cwd=Path(__file__).resolve().parents[1], check=True)
