import csv
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import pytest
from scanellome_db.config import GENERA
from scanellome_db.core import write_fasta
from scanellome_db.metadata import annotated_records, fields, previous, version
from scanellome_db.representatives import build_representatives, cluster, cluster_map
from scanellome_db.releases import assemble_global


def tools():
    names = [shutil.which("cd-hit-est"), shutil.which("cd-hit-est-2d")]
    if not all(names):
        pytest.skip("CD-HIT absent")
    return names


def test_numeric_versions_can_skip_releases(repo):
    genus = GENERA["he"]
    src = repo.fasta / (genus + "_2025.3.fasta")
    shutil.copy(src, repo.fasta / (genus + "_2026.10.fasta"))
    shutil.copy(src, repo.fasta / (genus + "_2026.2.fasta"))
    assert previous(repo, genus).name == genus + "_2026.10.fasta"
    assert (
        version("2026.2")
        < version("2026.10")
        < version("2027.1.rc1")
        < version("2027.1")
    )


def test_protected_representative_survives_a_longer_candidate(tmp_path):
    one, two = tools()
    rng = random.Random(11)
    seq = "".join(rng.choices("ACGT", k=1200))

    def record(acc, sequence):
        return (
            acc
            + ",GENUS=Hetorquevirus,GROUP=n/a,SPECIES=Hetorquevirus_hominid1,GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True",
            sequence,
        )

    old = {"AC123456": record("AC123456", seq)}
    new = {"AC123457": record("AC123457", seq + "ACGT" * 20)}
    selected, links = cluster(new, 0.92, tmp_path, "protected", two, protected=old)
    assert not selected and links["AC123457"] == "AC123456"


def test_cluster_mixing_species_is_blocked(tmp_path):
    path = tmp_path / "bad.clstr"
    path.write_text(
        ">Cluster 0\n0 100nt, >AC123456,... *\n1 100nt, >AC123457,... at +/95%\n"
    )

    def h(acc, sp):
        return (
            acc
            + f",GENUS=Hetorquevirus,GROUP=n/a,SPECIES={sp},GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True",
            "ACG",
        )

    with pytest.raises(ValueError, match="Cross-species"):
        cluster_map(
            path,
            {"AC123456": h("AC123456", "s1"), "AC123457": h("AC123457", "s2")},
            {"AC123456"},
        )


def test_existing_records_kept_byte_for_byte_and_global_is_separate(repo, tmp_path):
    one, two = tools()
    genus = GENERA["he"]
    old = repo.fasta / (genus + "_2025.3.fasta")
    old.write_bytes(old.read_bytes().replace(b"\n", b"\r\n"))
    before = old.read_bytes()
    result = build_representatives(
        repo, genus, tmp_path / "reps", release="2026.7", cdhit=one, cdhit2d=two
    )
    assert result["removed_representatives"] == 0
    assert (tmp_path / "reps" / (genus + "_2026.7.fasta")).read_bytes() == before
    target = assemble_global(
        repo,
        tmp_path / "global",
        release="2026.7",
        inputs={genus: tmp_path / "reps" / (genus + "_2026.7.fasta")},
    )
    assert len(annotated_records(target)) == 12
    assert old.read_bytes() == before


def test_ci_adapter_and_local_cli_generate_identical_fasta(repo, tmp_path):
    tools()
    from scanellome_db.registry import Entry, encode, refresh_json

    accessions = repo.history.read_text().splitlines()
    (repo.src / "accessions.tsv").write_bytes(encode({
        acc: Entry("integrated", "fixture", True, True, "fixture")
        for acc in accessions
    }))
    refresh_json(repo.src)
    for arguments in (
        ["init", "-q"],
        ["config", "user.name", "Test"],
        ["config", "user.email", "test@example.invalid"],
        ["add", "."],
        ["commit", "-qm", "Fixture"],
    ):
        subprocess.run(["git", "-C", str(repo.root), *arguments], check=True, capture_output=True)
    script = Path(__file__).resolve().parents[1] / ".github/scripts/run_database.py"
    local = tmp_path / "local"
    subprocess.run(
        [
            sys.executable,
            "-m",
            "scanellome_db",
            "candidate-refresh",
            "he",
            "--repo",
            str(repo.root),
            "--out",
            str(local),
            "--version",
            "2026.1",
        ],
        check=True,
        capture_output=True,
    )
    runner = tmp_path / "runner"
    runner.mkdir()
    env = dict(
        os.environ,
        RUNNER_TEMP=str(runner),
        GITHUB_STEP_SUMMARY=str(tmp_path / "summary.md"),
        REQUEST_MODE="representatives",
        REQUEST_GENERA="he",
        REQUEST_VERSION="2026.1",
        REQUEST_THREADS="1",
    )
    subprocess.run(
        [sys.executable, str(script)],
        cwd=repo.root,
        env=env,
        check=True,
        capture_output=True,
    )
    genus = GENERA["he"]
    assert (local / "representatives" / genus / (genus + "_2026.1.fasta")).read_bytes() == (
        runner / "scanellome/representatives" / genus / (genus + "_2026.1.fasta")
    ).read_bytes()


def test_legacy_ictv_header_is_repaired_and_reported(repo, tmp_path):
    one, two = tools()
    genus = GENERA["lamed"]
    old = repo.fasta / (genus + "_2025.3.fasta")
    old.write_bytes(old.read_bytes().replace(b",ICTV=True", b""))
    before = old.read_bytes()
    result = build_representatives(
        repo, genus, tmp_path / "repaired", release="2026.1", cdhit=one, cdhit2d=two
    )
    final = annotated_records(tmp_path / "repaired" / (genus + "_2026.1.fasta"))
    assert all(fields(h)["ICTV"] == "True" for h, _ in final.values())
    assert result["removed_representatives"] == 0
    assert (
        "missing_ictv_completed_from_lookup"
        in (tmp_path / "repaired/historical_review.tsv").read_text()
    )
    assert old.read_bytes() == before
