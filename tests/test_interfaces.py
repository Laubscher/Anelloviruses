from pathlib import Path
import importlib
import os
import pkgutil
import subprocess
import sys
import pytest
import yaml
import scanellome_db
from scanellome_db.config import GENERA, PRERELEASE_GENERA, select_genera
from scanellome_db.publication import Publisher, update_index
from scanellome_db.visualization.collect import read_genus


def test_all_modules_import_without_running_a_pipeline():
    for module in pkgutil.walk_packages(
        scanellome_db.__path__, scanellome_db.__name__ + "."
    ):
        importlib.import_module(module.name)


def test_aliases_and_groups():
    assert select_genera(["ttmv", "Betatorquevirus"]) == [GENERA["beta"]]
    assert len(select_genera(["small"])) == 6
    assert len(select_genera(["primates"])) == 13


def test_tree_collection_supports_grouped_genus(repo):
    data, metadata, stats = read_genus(repo.root, GENERA["alpha"], "2025.3")
    assert stats["n"] == stats["r"] == 1


def test_publisher_uses_explicit_repository(repo, tmp_path):
    service = Publisher(repo.root)
    assert service.repo == repo.root
    assert update_index(
        '<a href="https://github.com/Laubscher/Anelloviruses/releases/tag/Yodtorquevirus_2023.1">Yodtorquevirus_2023.1</a>',
        [dict(genus="Yodtorquevirus", version="2026.3", tag="Yodtorquevirus_2026.3")],
    ).endswith("Yodtorquevirus_2026.3</a>")


def test_global_only_genera_never_become_individual_prereleases(repo):
    service = Publisher(repo.root)
    paths = [
        f"FASTA/{genus}_2026.1.fasta" for genus in [*GENERA.values(), "Anellovirus"]
    ]
    service.git = lambda *args: (
        ("\0".join(paths) + "\0").encode() if args[0] == "diff" else b""
    )
    service.blob = lambda ref, path: (
        repo.fasta / Path(path).name.replace("2026.1", "2025.3")
    ).read_bytes()
    result = service.candidates("a" * 40, "b" * 40)
    assert {row["genus"] for row in result} == set(PRERELEASE_GENERA)
    assert len(result) == 9
    workflow = (
        Path(__file__).parents[1] / ".github/workflows/prerelease-genus.yml"
    ).read_text()
    assert "FASTA/*_20*.fasta" not in workflow
    for genus in (
        "Omegatorquevirus",
        "Epsilontorquevirus",
        "Zetatorquevirus",
        "Anellovirus",
    ):
        assert f"FASTA/{genus}_20" not in workflow


def test_workflows_call_the_shared_package():
    root = Path(__file__).resolve().parents[1]
    for path in (root / ".github/workflows").glob("*.yml"):
        data = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
        assert "on" in data and "jobs" in data
    assert not (root / ".github/scripts/bg_engine").exists()
    assert (
        "pip install '.[all]'" in (root / ".github/workflows/database.yml").read_text()
    )


def test_moving_visualizer_does_not_republish_pages(repo):
    service = Publisher(repo.root)
    service.blob = lambda ref, path: (
        b"same content"
        if (ref == "before" and path.startswith(".github/"))
        or (ref == "after" and path.startswith("scanellome_db/"))
        else None
    )
    assert not service.assets_changed("before", "after")


def test_changing_visualizer_requests_refresh(repo):
    service = Publisher(repo.root)
    service.blob = lambda ref, path: (
        ref.encode() if path.startswith("scanellome_db/") else None
    )
    assert service.assets_changed("before", "after")


@pytest.mark.parametrize(
    "previous, updated, refresh",
    [
        (None, b"new workflow", True),
        (b"old workflow", b"new workflow", True),
        (b"same workflow", b"same workflow", False),
        (b"old workflow", None, False),
        (None, None, False),
    ],
)
def test_workflow_changes_request_refresh_when_present(repo, previous, updated, refresh):
    service = Publisher(repo.root)
    revisions = {"before": previous, "after": updated}
    service.blob = lambda ref, path: (
        revisions[ref] if path == ".github/workflows/prerelease-genus.yml" else None
    )
    assert service.assets_changed("before", "after") is refresh


def test_shell_preserves_relative_user_paths(repo, tmp_path):
    source = tmp_path / "relative.fa"
    source.write_text(">NZ123456\n" + "ATG" + "CAA" * 598 + "TAA\n")
    script = Path(__file__).resolve().parents[1] / "src/UPDATE.sh"
    subprocess.run(
        [
            "bash",
            str(script),
            "import",
            "he",
            "--repo",
            str(repo.root),
            "--fasta",
            "relative.fa",
            "--orf1",
            "--out",
            "relative-input",
        ],
        cwd=tmp_path,
        check=True,
        capture_output=True,
    )
    assert (tmp_path / "relative-input/snapshot.json").is_file()
