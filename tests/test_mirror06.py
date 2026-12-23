"""Exercise the complete family survey with artificial metadata and offline fixtures."""
import csv
import json
from pathlib import Path
import zipfile

import pytest

from scanellome_db import mirror, mirror_catalog
from scanellome_db.acquisition import collect, import_fasta, load_snapshot
from scanellome_db.config import UNCLASSIFIED
from scanellome_db.core import digest
from scanellome_db.policy import CurationPolicy
from test_family_collection_2026_2 import BETA, Client, record
from test_no_hit_retry import KEY, ledger, register

OUTSIDE = "Gyrovirus"


def read(folder, name="audit.tsv"):
    with (folder / name).open(newline="") as stream:
        return {row["accession"]: row for row in csv.DictReader(stream, delimiter="\t")}


def run(repo, folder, client, genera=("unclassified",)):
    return collect(repo, list(genera), folder, client=client, family_survey=True)


def test_pinned_vmr_scope():
    references = mirror_catalog.exemplars()
    assert len(references) == 243 and len(mirror_catalog.genera()) == 37
    assert len(mirror_catalog.CATALOGUE) == 12
    assert sum(r[0] not in mirror_catalog.CATALOGUE for r in references.values()) == 144
    assert mirror_catalog.ictv_genus("MF187212.2") == "Chitorquevirus"


def test_every_host_audited_without_release(repo, tmp_path):
    folder = tmp_path / "input"
    client = Client({"AA100001.1": record("AA100001.1", "pig", genus=BETA),
                     "AA100002.1": record("AA100002.1", None, genus=BETA),
                     "AA100003.1": record("AA100003.1", "human", genus=OUTSIDE),
                     "AA100004.1": record("AA100004.1", "pig"),
                     "AA100005.1": record("AA100005.1", None)})
    info = run(repo, folder, client)
    assert info["family_counts"] == {"PENDING": 5}
    assert info["mirror"]["pending_scopes"] == {"catalogue": 2, "external": 1, "unresolved": 2}
    rows = read(folder / "mirror")
    assert set(rows) == set(client.fetched)
    assert rows["AA100001.1"]["status"] == rows["AA100002.1"]["status"] == "Reported only"
    assert all(not v["suggested_genus"] for v in rows.values())
    assert set(read(folder / "mirror", "review.tsv")) == {"AA100001.1", "AA100002.1", "AA100003.1"}
    assert set(f.name for f in (folder / "mirror").iterdir()) == set(mirror.REPORTS)
    assert not (folder / "Unclassified.fasta").read_bytes()
    assert all(b"AGCTNR" not in f.read_bytes() for f in (folder / "mirror").iterdir())
    _, work, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert not any(work.values())


def test_discordant_named_record_is_not_overwritten(repo, tmp_path):
    key, folder = "AA100101.1", tmp_path / "input"
    client = Client({key: record(key, "human", genus=OUTSIDE)}, beta=[key])
    run(repo, folder, client, ("beta",))
    row = read(folder / "mirror")[key]
    assert row["selection"] == "PENDING" and row["status"] == "Conflict"
    assert row["reported_genus"] == OUTSIDE and row["source_genus"] == BETA
    assert not (folder / (BETA + ".fasta")).read_bytes()


def test_external_retry_stays_open(repo, tmp_path):
    register(repo)
    ledger(repo, UNCLASSIFIED)
    before = repo.history.read_bytes()
    key, folder = KEY + ".1", tmp_path / "input"
    info = run(repo, folder, Client({key: record(key, "human", genus=OUTSIDE)}))
    assert info["retry_no_hit"] == {KEY: UNCLASSIFIED}
    for _ in range(2):
        raw, work, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
        assert raw["retry_no_hit"] == {} and not any(work.values())
    assert repo.history.read_bytes() == before
    assert json.loads((folder / "snapshot.json").read_bytes())["retry_no_hit"] == {KEY: UNCLASSIFIED}


def test_local_tree_precedes_host_and_never_promotes(repo, tmp_path, monkeypatch):
    pytest.importorskip("Bio.Phylo")
    mock = {"A1": (BETA, ""), "A2": (BETA, ""), "B1": (OUTSIDE, ""), "B2": (OUTSIDE, "")}
    monkeypatch.setattr(mirror_catalog, "exemplars", lambda: mock)
    file = repo.root / "config/family_taxonomy.nwk"
    file.parent.mkdir(exist_ok=True)
    file.write_text("((Q1.1,Q2.1,A1,A2),(Q3.1,Q4.1,B1,B2),Q5.1);")
    folder = tmp_path / "input"
    client = Client({"Q1.1": record("Q1.1", "pig"), "Q2.1": record("Q2.1"),
                     "Q3.1": record("Q3.1", "human"), "Q4.1": record("Q4.1", "human", genus=BETA),
                     "Q5.1": record("Q5.1", "pig")})
    run(repo, folder, client)
    rows = read(folder / "mirror")
    assert rows["Q1.1"]["suggested_genus"] == rows["Q2.1"]["suggested_genus"] == BETA
    assert rows["Q3.1"]["suggested_genus"] == OUTSIDE
    assert rows["Q4.1"]["status"] == "Conflict" and not rows["Q4.1"]["suggested_genus"]
    assert rows["Q5.1"]["status"] == "Unresolved"
    assert all(r["selection"] == "PENDING" for r in rows.values())
    _, work, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert not any(work.values())
    assert not list((folder / "mirror").glob("*.nwk"))
    summary = json.loads((folder / "mirror/summary.json").read_bytes())
    assert summary["tree_sha256"] == digest(file)
    local, _ = mirror.archive_local(folder / "mirror/audit.tsv", tmp_path / "local")
    assert not read(local)["Q1.1"]["suggested_genus"]
    with_tree, _ = mirror.archive_local(folder / "mirror/audit.tsv", tmp_path / "local", tree=file)
    assert read(with_tree) == rows


@pytest.mark.parametrize("target", mirror.REPORTS)
def test_changed_audit_files_fail_replay(repo, tmp_path, target):
    folder = tmp_path / "input"
    run(repo, folder, Client({}))
    (folder / "mirror" / target).write_text("invalid")
    with pytest.raises(ValueError, match="family survey mirror"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


@pytest.mark.parametrize("header", ["MF187212.1", "AA123456.1,GENUS=Gyrovirus"])
def test_external_local_import_fails_before_snapshot(repo, tmp_path, header):
    path = tmp_path / "test.fasta"
    path.write_text(">" + header + "\nACGT\n")
    with pytest.raises(ValueError, match="External"):
        import_fasta(repo, BETA, path, tmp_path / "work")
    assert not (tmp_path / "work").exists()


def test_zip_replay_and_private_history(repo, tmp_path):
    folder, home = tmp_path / "input", tmp_path / "local"
    info = run(repo, folder, Client({"Q1.1": record("Q1.1", "human"), "Q2.1": record("Q2.1")}))
    info.pop("mirror")  # Simulate the previous checkpoint format.
    archive = tmp_path / "old.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.write(folder / "family_survey.tsv", "input/family_survey.tsv")
        z.writestr("input/snapshot.json", json.dumps(info))
        z.writestr("../outside", "This file must never be extracted")
    target, summary = mirror.archive_local(archive, home)
    assert summary["total"] == 2 and not (tmp_path / "outside").exists()
    assert set(f.name for f in target.iterdir()) == set(mirror.REPORTS)
    assert mirror.archive_local(archive, home)[0] == target
    smaller, _ = mirror.archive_local(archive, home, pending_only=True)
    assert smaller != target and set(read(smaller)) == {"Q2.1"}
    (target / "audit.tsv").write_text("changed")
    with pytest.raises(ValueError, match="changed"):
        mirror.archive_local(archive, home)
    with pytest.raises(ValueError, match="outside"):
        mirror.archive_local(archive, Path(mirror.__file__).parent / "reports")
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("input/family_survey.tsv", "changed")
        z.writestr("input/snapshot.json", json.dumps(info))
    with pytest.raises(ValueError, match="changed"):
        mirror.archive_local(archive, home)
