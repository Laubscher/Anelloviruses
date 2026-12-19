import json
import shutil

import pytest

from scanellome_db.candidate_cycle import _build_genus, candidate_cycle
from scanellome_db.candidate_state import json_bytes, load_candidate, review_key, sha
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.registry import Entry, encode, migrate_bytes, parse, refresh_json
from scanellome_db.review_removal import eligible_removals


GENUS = "Alphatorquevirus"


@pytest.fixture
def quality_repo(repo, tmp_path):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    (header, seq), = read_fasta(published)
    group = repo.src / f"db_{GENUS}-A" / f"{GENUS}-hominid1"
    write_fasta(group / "XY123451.fasta", [("XY123451", seq[:-1])])
    write_fasta(group / "XY123452.Pt.fasta", [("XY123452", seq[:-2])])
    alt = "XY123452," + header.split(",", 1)[1].replace("Homo_sapiens", "Pan_troglodytes")
    write_fasta(published, [(header, seq), (alt, seq[:-2])])
    entries = parse(migrate_bytes(repo.root))
    entries["XY123453"] = Entry("review", "possible_internal_stop", False, False, "apply")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    refresh_json(repo.src)
    items = [dict(accession="XY123453", sequence=sequence, origin="fixture",
                  reasons=["possible_internal_stop"], kind=kind)
             for kind, sequence in (("orf1", seq), ("download", seq + "AAA"))]
    _build_genus(repo, GENUS, tmp_path / "base", requested_version="2026.1", threads=1, observations=items)
    bundle = load_candidate(repo, GENUS)
    assert eligible_removals(GENUS, bundle) == {
        review_key("XY123451", seq[:-1]): "XY123451",
        review_key("XY123452", seq[:-2]): "XY123452",
        review_key("XY123453", seq): "XY123453",
    }
    return repo, bundle


def decision(bundle, acc):
    key, = [k for k, v in eligible_removals(GENUS, bundle).items() if v == acc]
    return dict(action="exclude", review_id=key, species="", actor="curator",
                request_id="f"*32, expected_state_sha256=bundle["state_sha256"])


def submit(repo, path, request):
    return candidate_cycle(repo, [GENUS], path, refresh_only=True, resolution=request)


@pytest.mark.parametrize("acc", ["XY123451", "XY123452", "XY123453"])
def test_review_removal_archives_only_the_confirmed_accession(quality_repo, tmp_path, acc):
    repo, bundle = quality_repo
    before = parse(repo.history.read_bytes())
    saved = {p: p.read_bytes() for p in [*repo.fasta.glob("*.fasta"), *repo.src.glob("db_*/*/*.fasta")]}
    request = decision(bundle, acc)
    assert submit(repo, tmp_path / "remove", request)["status"] == "ready"
    after = load_candidate(repo, GENUS)
    files = after["files"]
    assert all(path.read_bytes() == raw for path, raw in saved.items())
    assert all(files[name] == raw for name, raw in bundle["files"].items() if name.startswith("sequences/"))
    assert set(eligible_removals(GENUS, after).values()) == {"XY123451", "XY123452", "XY123453"} - {acc}
    for name in ("all_sequences.fasta", "representatives.fasta"):
        assert acc.encode() not in files[name]
    registry = parse(repo.history.read_bytes())
    assert registry[acc].status == "excluded" and registry[acc].reason == "manual_exclusion"
    assert registry[acc].in_database == before[acc].in_database
    assert registry[acc].in_history == before[acc].in_history
    assert {key for key in before if before[key] != registry[key]} == {acc}
    review = json.loads(files["review.json"])
    for row in review["records"].values():
        if row["accession"] == acc:
            assert row["status"] == "rejected" and row["resolution"] == request
        else:
            assert row["status"] == "open"
    with pytest.raises(ValueError):
        submit(repo, tmp_path / "again", request)


def test_review_removal_requires_an_unambiguous_snapshot(quality_repo):
    _, bundle = quality_repo
    files = bundle["files"]
    assert not eligible_removals("Betatorquevirus", bundle)
    records = json.loads(files["review.json"])["records"]
    source = next(k for k, row in records.items() if row["kinds"] == ["download"])
    records[source]["reasons"] = ["other_genus"]
    files["review.json"] = json_bytes(json.loads(files["review.json"]) | {"records": records})
    bundle["state"]["review_sha256"] = sha(files["review.json"])
    members = json.loads(files["members.json"])
    members["other"] = dict(status="eligible", representative="XY123452")
    files["members.json"] = json_bytes(members)
    bundle["state"]["members_sha256"] = sha(files["members.json"])
    assert list(eligible_removals(GENUS, bundle).values()) == ["XY123451"]
    files["members.json"] += b" "
    assert not eligible_removals(GENUS, bundle)


def test_request_and_source_guards(quality_repo, tmp_path):
    repo, bundle = quality_repo
    request = decision(bundle, "XY123451")
    before = repo.history.read_bytes()
    for i, edit in enumerate((dict(actor=""), dict(request_id=""), dict(expected_state_sha256=None),
                              dict(species="unrelated"), dict(review_id="0"*64))):
        with pytest.raises(ValueError):
            submit(repo, tmp_path / f"invalid-{i}", request | edit)
    source, = repo.src.glob("db_*/*/XY123451.fasta")
    source.write_bytes(source.read_bytes() + b"A\n")
    with pytest.raises(ValueError, match="has changed"):
        submit(repo, tmp_path / "changed", request)
    assert repo.history.read_bytes() == before
    assert load_candidate(repo, GENUS)["files"] == bundle["files"]


def test_review_removal_rolls_back_failed_verification(quality_repo, tmp_path, monkeypatch):
    repo, bundle = quality_repo
    before = {p: p.read_bytes() for p in (repo.history, repo.src / "accessions.json")}

    def fail(*args):
        raise ValueError("final check failed")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="final check failed"):
        submit(repo, tmp_path / "rollback", decision(bundle, "XY123452"))
    assert all(path.read_bytes() == data for path, data in before.items())
    assert load_candidate(repo, GENUS)["files"] == bundle["files"]
