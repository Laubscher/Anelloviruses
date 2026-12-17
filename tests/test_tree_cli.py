"""Tree checks use the same inputs in local commands and CI."""

import importlib.util
import json
from pathlib import Path

import pytest

from scanellome_db.cli import main
from scanellome_db.visualization.collect import inspect_genus, TreeInputError


def test_tree_check_selects_latest_genus_version_and_reports_all_blockers(repo, tmp_path, monkeypatch):
    from scanellome_db.visualization import trees

    monkeypatch.setattr(trees, "build", lambda *a, **k: pytest.fail("Check must not build a tree"))
    source = repo.fasta / "Alphatorquevirus_2025.3.fasta"
    (repo.fasta / "Alphatorquevirus_2026.10.fasta").write_bytes(source.read_bytes())
    (repo.fasta / "Alphatorquevirus_2026.3.fasta").write_bytes(source.read_bytes())
    target = tmp_path / "check.json"
    assert main(["tree", "alpha", "--check", "--repo", str(repo.root), "--out", str(target)]) == 0
    assert json.loads(target.read_text())["version"] == "2026.10"
    database = next(repo.src.glob("db_Alphatorquevirus-*/*/*.fasta"))
    database.write_text(">AC000000\nATGTAATAA\n")
    target = tmp_path / "blocked.json"
    assert main(["tree", "alpha", "--check", "--repo", str(repo.root), "--out", str(target)]) == 1
    report = json.loads(target.read_text())
    assert report["ready"] is False
    assert {row["code"] for row in report["issues"]} >= {"orf1_translation", "representative_sequence"}


def test_failed_tree_build_keeps_full_input_report_without_tree_file(repo, tmp_path, monkeypatch):
    from scanellome_db.visualization import trees

    report = inspect_genus(repo.root, "Alphatorquevirus", "2025.3")
    report["ready"] = False
    report["issues"] = [{"code": "review", "accession": "AC000000", "path": "src/record.fasta", "detail": "Review required"}]

    def blocked(*args, **kwargs):
        raise TreeInputError(report)

    monkeypatch.setattr(trees, "build", blocked)
    output = tmp_path / "alpha.json"
    assert main(["tree", "alpha", "--repo", str(repo.root), "--out", str(output)]) == 1
    assert not output.exists()
    assert json.loads(output.with_suffix(".inputs.json").read_text()) == report


def test_ci_checks_remaining_genera_after_first_failure(tmp_path, monkeypatch):
    path = Path(__file__).parents[1] / ".github/scripts/run_database.py"
    spec = importlib.util.spec_from_file_location("tree_ci_adapter", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    monkeypatch.setenv("REQUEST_MODE", "tree-check")
    monkeypatch.setenv("REQUEST_GENERA", "alpha beta gamma")
    monkeypatch.setenv("RUNNER_TEMP", str(tmp_path))
    monkeypatch.setenv("GITHUB_STEP_SUMMARY", str(tmp_path / "summary.md"))
    calls = []

    def fake_main(command):
        calls.append(command)
        Path(command[command.index("--out") + 1]).write_text("{}")
        return int(len(calls) == 1)

    monkeypatch.setattr(module, "main", fake_main)
    with pytest.raises(RuntimeError, match="Alphatorquevirus"):
        module.run()
    assert [command[1] for command in calls] == ["Alphatorquevirus", "Betatorquevirus", "Gammatorquevirus"]
    assert all("--check" in command for command in calls)
    assert len(list((tmp_path / "scanellome").glob("*.json"))) == 3
