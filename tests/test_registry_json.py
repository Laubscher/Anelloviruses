"""The TSV is canonical, including after a partial JSON write."""

import json
import re
from unittest.mock import patch

import pytest

from scanellome_db import registry
from scanellome_db.application import apply_run
from scanellome_db.cli import main
from scanellome_db.config import APPLICATION_MARKER
from test_registry_application import stage


@pytest.mark.parametrize("after_write", [False, True])
def test_json_write_interruption_is_resumable(repo, tmp_path, after_write):
    source, out = stage(repo, tmp_path, accepted=["XY555001"])
    target = repo.src / "accessions.json"
    real = registry.atomic_bytes

    def interrupt(path, data):
        if path == target:
            if after_write:
                real(path, data)
            raise OSError("simulated JSON write failure")
        real(path, data)

    with patch.object(registry, "atomic_bytes", interrupt), pytest.raises(OSError):
        apply_run(repo, out)
    assert (repo.src / APPLICATION_MARKER).exists()
    assert registry.parse(source.read_bytes())["XY555001"].in_database
    assert apply_run(repo, out)["status"] == "applied"
    expected = registry.as_dictionary(registry.parse(source.read_bytes()))
    assert json.loads(target.read_bytes()) == expected
    target.write_text('{"BAD": {}}')
    apply_run(repo, out)
    assert json.loads(target.read_bytes()) == expected
    assert not (repo.src / APPLICATION_MARKER).exists()


def test_cli_rebuild_and_viewer_follow_tsv(repo, tmp_path, capsys):
    source = repo.src / "accessions.tsv"
    source.write_bytes(
        registry.update_bytes(
            registry.migrate_bytes(repo.root),
            (),
            (),
            (),
            [("XY555002", "review", "suspected_recombinant")],
        )
    )
    before = source.read_bytes()
    page = tmp_path / "lookup.html"
    assert (
        main(
            [
                "registry",
                "XY555002.1",
                "--repo",
                str(repo.root),
                "--rebuild-json",
                "--html",
                str(page),
            ]
        )
        == 0
    )
    assert "XY555002\treview\tsuspected_recombinant" in capsys.readouterr().out
    expected = registry.as_dictionary(registry.parse(before))
    assert json.loads((repo.src / "accessions.json").read_bytes()) == expected
    embedded = re.search(r'id="records">(.*?)</script>', page.read_text(), re.S)[1]
    assert json.loads(embedded) == expected
    assert source.read_bytes() == before


def test_no_json_written_during_read_only_lookup(repo, capsys):
    source = repo.src / "accessions.tsv"
    source.write_bytes(registry.migrate_bytes(repo.root))
    assert main(["registry", "XY555003", "--repo", str(repo.root)]) == 0
    assert "not_found" in capsys.readouterr().out
    assert not (repo.src / "accessions.json").exists()
