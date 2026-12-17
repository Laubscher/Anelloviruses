"""Transaction checks for the accession registry."""

import json
from unittest.mock import patch

import pytest

from scanellome_db import application as app
from scanellome_db.config import APPLICATION_MARKER, save_json, source_fingerprint
from scanellome_db.core import digest
from scanellome_db.registry import migrate_bytes, parse


def stage(repo, tmp_path, *, accepted=(), decisions=(), no_orf=(), registry_only=False):
    registry = repo.src / "accessions.tsv"
    registry.write_bytes(migrate_bytes(repo.root))
    if registry_only:
        archive = repo.root / "archive/accessions"
        archive.mkdir(parents=True)
        for path in (
            repo.src / "acc.csv",
            repo.src / "AC_list",
            repo.root / "config/curation.tsv",
        ):
            path.rename(archive / path.name)
    output = tmp_path / "review"
    output.mkdir()
    for acc in accepted:
        source = next(repo.src.glob("db_Hetorquevirus-*/*/*.fasta"))
        target = (
            output
            / "staging/src"
            / source.parent.relative_to(repo.src)
            / (acc + ".fasta")
        )
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(f">{acc}\nACGT\n")
    entries = app.prepared_files(repo.src, output)
    save_json(
        output / "run.json",
        {
            "schema": "scanellome-review-v1",
            "status": "prepared",
            "metadata_sha256": repo.metadata_fingerprint(),
            "source_sha256": source_fingerprint(repo.src),
            "acc_sha256": digest(registry),
            "additions_sha256": {e["prepared"]: e["sha256"] for e in entries},
            "no_complete_orfs": list(no_orf),
            "registry_decisions": list(decisions),
        },
    )
    return registry, output


def test_registry_is_sufficient_without_live_legacy_files(repo, tmp_path):
    registry, out = stage(
        repo,
        tmp_path,
        registry_only=True,
        accepted=["XY000010"],
        no_orf=["XY000011"],
        decisions=[["XY000011", "processed", "no_complete_ORF"]],
    )
    repo = type(repo)(repo.root)
    assert app.apply_run(repo, out)["applied_sequences"] == 1
    rows = parse(registry.read_bytes())
    assert rows["XY000010"].status == "integrated"
    assert rows["XY000011"].reason == "no_complete_orf1"
    assert app.apply_run(repo, out)["status"] == "applied"
    assert not (repo.src / "acc.csv").exists()


def test_decisions_without_additions_survive_repeated_apply(repo, tmp_path):
    legacy = (repo.src / "acc.csv").read_bytes()
    registry, out = stage(
        repo,
        tmp_path,
        decisions=[
            ["XY000001", "review", "ambiguous"],
            ["XY000002", "excluded", "too_short"],
            ["XY000003", "deferred", "manual_review"],
        ],
        no_orf=["XY000004"],
    )
    info = app.apply_run(repo, out)
    assert info["applied_sequences"] == 0
    assert info["acc_no_complete_orf_accessions"] == ["XY000004"]
    after = registry.read_bytes()
    rows = parse(after)
    assert rows["XY000001"].status == "review"
    assert rows["XY000002"].status == "excluded"
    assert rows["XY000003"].status == "deferred"
    assert not rows["XY000004"].in_database
    assert app.apply_run(repo, out) == info
    assert registry.read_bytes() == after
    assert (repo.src / "acc.csv").read_bytes() == legacy


@pytest.mark.parametrize("after_write", [False, True])
def test_resume_registry_update(repo, tmp_path, after_write):
    registry, out = stage(
        repo,
        tmp_path,
        accepted=["XY000005"],
        decisions=[["XY000006", "review", "manual_review"]],
    )
    before = registry.read_bytes()
    real = app.atomic_bytes

    def interrupt(path, data):
        if path == registry:
            if after_write:
                real(path, data)
            raise OSError("simulated power loss")
        real(path, data)

    with patch.object(app, "atomic_bytes", interrupt), pytest.raises(OSError):
        app.apply_run(repo, out)
    assert (repo.src / APPLICATION_MARKER).exists()
    assert (out / "accessions.before.tsv").read_bytes() == before
    pending = (out / "accessions.after.tsv").read_bytes()
    assert registry.read_bytes() == (pending if after_write else before)
    with patch.object(
        app, "publish_file", side_effect=AssertionError("duplicate write")
    ):
        assert app.apply_run(repo, out)["applied_sequences"] == 1
    rows = parse(registry.read_bytes())
    assert rows["XY000005"].in_database
    assert rows["XY000006"].status == "review"
    assert registry.read_bytes() == pending
    assert not (repo.src / APPLICATION_MARKER).exists()
    assert app.apply_run(repo, out)["status"] == "applied"


@pytest.mark.parametrize(
    "target", ["accessions.before.tsv", "accessions.after.tsv", "run.json"]
)
def test_resume_rejects_changed_transaction_inputs(repo, tmp_path, target):
    registry, out = stage(repo, tmp_path, accepted=["XY000007"])
    before = registry.read_bytes()
    with (
        patch.object(app, "publish_file", side_effect=OSError("interrupted")),
        pytest.raises(OSError),
    ):
        app.apply_run(repo, out)
    path = out / target
    if target == "run.json":
        plan = json.loads(path.read_text())
        plan["registry_decisions"] = [["XY000008", "excluded", "too_short"]]
        save_json(path, plan)
    else:
        path.write_bytes(path.read_bytes() + b"!")
    with pytest.raises(ValueError, match="changed|does not match"):
        app.apply_run(repo, out)
    assert registry.read_bytes() == before
    assert not list(repo.src.glob("db_*/*/XY000007.fasta"))


def test_blocked_accession_cannot_be_staged_as_integrated(repo, tmp_path):
    (repo.src / "AC_list/AC_duplicates.txt").write_text("XY000009\n")
    registry, out = stage(repo, tmp_path, accepted=["XY000009"])
    before = registry.read_bytes()
    with pytest.raises(ValueError, match="registry"):
        app.apply_run(repo, out)
    assert registry.read_bytes() == before
    assert not list(repo.src.glob("db_*/*/XY000009.fasta"))
