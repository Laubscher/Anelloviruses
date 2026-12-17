import json
from pathlib import Path

import pytest

from scanellome_db.candidate_trees import build_previews, discover
from scanellome_db.cli import main
from scanellome_db.visualization.publish import validate


def export(root, genus="Alphatorquevirus", version="2026.1.rc2"):
    path = root / genus
    path.mkdir(parents=True)
    (path / "run.json").write_text(json.dumps({
        "schema": "scanellome-representatives-v1", "genus": genus, "version": version,
    }))
    return path


def test_download_or_classification_result_does_not_start_tree(repo, tmp_path, monkeypatch):
    source = tmp_path / "classified"
    source.mkdir()
    (source / "run.json").write_text(json.dumps({"schema": "scanellome-review-v1", "status": "prepared"}))
    monkeypatch.setattr("scanellome_db.visualization.candidate.build_candidate", lambda *_args, **_kwargs: pytest.fail("No candidate export"))
    out = tmp_path / "trees"
    result = build_previews(repo, source, out)
    assert result["status"] == "skipped"
    assert result["exports"] == []
    assert "No completed representative exports" in (out / "index.html").read_text()


def test_all_candidate_exports_checked_after_one_build_fails(repo, tmp_path, monkeypatch):
    source = tmp_path / "exports"
    export(source)
    export(source, "Betatorquevirus", "2027.3.rc1")
    snapshots = {p: p.read_bytes() for p in source.rglob("*") if p.is_file()}
    attempted = []

    def build(_repo, folder, out, **options):
        assert options["alignment"] == "protein-x"
        attempted.append(folder.name)
        if folder.name == "Alphatorquevirus":
            raise ValueError("Input needs review")
        out.mkdir()
        return {"name": folder.name, "n": 3, "preview": {"input_kind": "candidate_representatives"}}

    monkeypatch.setattr("scanellome_db.visualization.candidate.build_candidate", build)
    monkeypatch.setattr("scanellome_db.visualization.render_pages.render_preview", lambda record: "<html>Provisional tree</html>")
    out = tmp_path / "trees"
    with pytest.raises(RuntimeError, match="Some candidate trees"):
        build_previews(repo, source, out)
    report = json.loads((out / "summary.json").read_text())
    assert attempted == ["Alphatorquevirus", "Betatorquevirus"]
    assert [row["status"] for row in report["exports"]] == ["failed", "ready"]
    assert (out / "Betatorquevirus_2027.3.rc1/preview.html").is_file()
    assert (out / "viewer-source.zip").is_file()
    assert (out / "Alphatorquevirus_2026.1.rc2/error.json").is_file()
    assert snapshots == {p: p.read_bytes() for p in source.rglob("*") if p.is_file()}


def test_duplicate_candidate_exports_are_not_silently_selected(tmp_path):
    export(tmp_path / "one")
    export(tmp_path / "two")
    with pytest.raises(ValueError, match="Multiple exports"):
        discover(tmp_path)


def test_symlink_manifest_cannot_import_external_export(tmp_path):
    original = export(tmp_path / "outside") / "run.json"
    root = tmp_path / "input"
    root.mkdir()
    (root / "run.json").symlink_to(original)
    with pytest.raises(ValueError, match="symlink"):
        discover(root)


def test_relative_parent_segments_resolve_to_the_export(tmp_path):
    folder = export(tmp_path / "input")
    source = tmp_path / "input" / ".." / "input"
    assert discover(source) == [("Alphatorquevirus", "2026.1.rc2", folder.resolve())]


def test_producer_revision_mismatch_stops_before_any_tree(repo, tmp_path):
    source = tmp_path / "exports"
    export(source)
    provenance = tmp_path / "provenance.json"
    provenance.write_text(json.dumps({"source_sha": "a" * 40}))
    with pytest.raises(ValueError, match="Source checkout differs"):
        build_previews(repo, source, tmp_path / "trees", provenance=provenance)
    assert not (tmp_path / "trees").exists()


def test_candidate_snapshot_is_never_accepted_as_release_tree():
    with pytest.raises(ValueError, match="cannot be published"):
        validate({"preview": {"input_kind": "candidate_representatives"}}, "Alphatorquevirus")


def test_cli_uses_same_candidate_interface_for_local_runs(repo, tmp_path):
    source = tmp_path / "empty"
    source.mkdir()
    out = tmp_path / "trees"
    assert main(["candidate-trees", "--repo", str(repo.root), "--input", str(source), "--out", str(out)]) == 0
    report = json.loads((out / "summary.json").read_text())
    assert report["status"] == "skipped"
    assert report["alignment"] == "protein-x"
