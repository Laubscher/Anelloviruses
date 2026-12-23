"""Registry-only retirement on a tiny, committed candidate and identity archive."""

from itertools import combinations
import json

import pytest

from scanellome_db import identity_store, registry
from scanellome_db.candidate_actions import git
from scanellome_db.candidate_annotations import empty_annotations
from scanellome_db.candidate_pages import validate_state
from scanellome_db.candidate_state import (
    empty_review, install_candidate, json_bytes, load_candidate, observe_review,
    sha, snapshot_files, tree_groups,
)
from scanellome_db.cleanup_nonrepresentatives import cleanup
from scanellome_db.config import GENERA
from scanellome_db.core import accession, read_fasta, write_fasta
from scanellome_db.representative_review import fasta_bytes
from test_candidate_links_2026_2 import sequence


G = GENERA["beta"]
DROP, KEEP, CANDIDATE = "XY940001", "XY940002", "XY940003"


def contents(root):
    return {p.relative_to(root): p.read_bytes() for p in root.rglob("*")
            if ".git" not in p.relative_to(root).parts and p.is_file()}


def pairs(repo):
    index = identity_store.read_index(repo.root, G)
    return list(identity_store.iter_rows(repo.root, G, index))


def commit(root):
    git(root, "add", ".")
    git(root, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "Fixture")


@pytest.fixture
def database(repo):
    published = repo.fasta / f"{G}_2025.3.fasta"
    (header, original), = read_fasta(published)
    header = header.replace("GENOTYPE=n/a", "GENOTYPE=A1")
    write_fasta(published, [(header, original)])
    leader = accession(header)
    rows = {leader: (header, original)}
    for key, n in [(DROP, 1), (KEEP, 2), (CANDIDATE, 240)]:
        rows[key] = (header.replace(leader, key), sequence(n))
        for path in (repo.src / f"db_{G}-A" / f"{G}-hominid1", repo.src / "db_Group-Beta/Beta-A"):
            write_fasta(path / (key + ".fasta"), [(key, rows[key][1])])
    with (repo.src / "acc.csv").open("a") as stream:
        stream.write(DROP + "\n")
    (repo.src / "accessions.tsv").write_bytes(registry.migrate_bytes(repo.root))
    registry.refresh_json(repo.src)
    (repo.src / "acc.csv").unlink()

    git(repo.root, "init", "-q")
    commit(repo.root)
    reps = {key: rows[key] for key in (leader, CANDIDATE)}
    members = {key: dict(status="eligible", representative=key if key in reps else leader,
                         sequence_sha256=sha(seq.encode())) for key, (_, seq) in rows.items()}
    annotations = empty_annotations(G)
    annotations["inherited"] = {
        key: dict(representative=leader, sequence_sha256=members[key]["sequence_sha256"], value="A1")
        for key in (DROP, KEEP)
    }
    review, sequences = empty_review(G), {}
    # Two old observations share one physical file. Only DROP references the other.
    for key, n in [(DROP, 10), (KEEP, 10), (DROP, 11)]:
        ident = observe_review(review, sequences, accession=key, sequence=sequence(n),
                               reasons=["no_hit"], origin="a" * 64)
        review["records"][ident]["status"] = "superseded"
    samples = {k + ".1": dict(source_host="NA", country="NA", collection_date="NA") for k in (DROP, KEEP)}
    data = fasta_bytes(rows)
    descriptor = dict(schema="scanellome-candidate-tree-snapshot-v1", fasta="candidate_sequences.fasta",
                      sha256=sha(data), groups=tree_groups(rows.values()), representatives=sorted(reps),
                      published_representatives=[leader], published_fasta_sha256=sha(published.read_bytes()))
    files, _ = snapshot_files(
        repo, G, fasta_bytes(reps), members, review, sequences, version="2026.2", samples=samples,
        annotations=annotations,
        tree_files={"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(descriptor)},
        counts=dict(representatives=2, eligible_sequences=4, tree_sequences=4, open_review=0),
    )
    install_candidate(repo, G, files, expected_state_hash=None)
    # Precomputed fixture counts. The cleanup must never realign remaining pairs.
    folder = repo.root / "identities"
    folder.mkdir()
    measurements = ((a, b, 1780 + i, 1800) for i, (a, b) in enumerate(combinations(sorted(rows), 2)))
    identity_store._write_index(folder / G, G, files["state.json"], identity_store.catalogue(G, files), measurements)
    assert len(pairs(repo)) == 6
    validate_state(G, load_candidate(repo, G))
    commit(repo.root)
    return repo


def test_preview_and_mixed_invalid_requests_do_not_write(database):
    repo = database
    before = contents(repo.root)
    preview = cleanup(repo.root, [DROP])
    assert preview["changed"] == 1 and preview["pairs_removed"] == 3
    assert preview["genera"] == [G] and preview["files_changed"] > 0
    assert contents(repo.root) == before
    # Alpha has published representatives but no candidate bundle in this fixture.
    public = accession(read_fasta(repo.fasta / f"{GENERA['alpha']}_2025.3.fasta")[0][0])
    for invalid in ("ZZ999999", public, CANDIDATE):
        with pytest.raises(ValueError):
            cleanup(repo.root, [DROP, invalid], apply=True)
        assert contents(repo.root) == before


def test_registry_only_retirement_preserves_other_rows_and_replays(database):
    repo = database
    old = load_candidate(repo, G)
    previous = registry.parse(repo.history.read_bytes())
    expected = [r for r in pairs(repo) if DROP not in r[:2]]
    public = contents(repo.fasta)
    result = cleanup(repo.root, [DROP], apply=True)
    assert result["changed"] == 1 and result["pairs_removed"] == 3
    assert result["genera"] == [G] and result["files_changed"] > 0
    entries = registry.parse(repo.history.read_bytes())
    assert entries[DROP].status == "excluded" and not entries[DROP].in_database
    assert entries[DROP].in_history
    assert "probable_incomplete_orf" in entries[DROP].reason.split("|")
    assert entries == {**previous, DROP: entries[DROP]}
    assert (repo.src / "accessions.json").read_bytes() == registry.json_bytes(repo.history.read_bytes())
    assert not list(repo.src.glob("db_*/*/" + DROP + ".fasta"))
    assert len(list(repo.src.glob("db_*/*/" + KEEP + ".fasta"))) == 2
    assert contents(repo.fasta) == public

    new = load_candidate(repo, G)
    validate_state(G, new)
    assert new["state"]["generation"] == old["state"]["generation"] + 1
    assert new["state"]["parent_state_sha256"] == old["state_sha256"]
    assert new["files"]["representatives.fasta"] == old["files"]["representatives.fasta"]
    assert not any(DROP.encode() in data for data in new["files"].values())
    assert KEEP in json.loads(new["files"]["members.json"])
    assert set(json.loads(new["files"]["annotations.json"])["inherited"]) == {KEEP}
    assert set(json.loads(new["files"]["samples.json"])) == {KEEP + ".1"}
    row, = json.loads(new["files"]["review.json"])["records"].values()
    assert row["accession"] == KEEP
    folder = repo.root / "candidates" / G
    shared, = (folder / "sequences").glob("*.fasta")
    assert shared == folder / row["sequence_file"]
    assert pairs(repo) == expected
    index = identity_store.read_index(repo.root, G)
    assert index["state_sha256"] == new["state_sha256"] and index["record_count"] == 3

    applied = contents(repo.root)
    again = cleanup(repo.root, [DROP], apply=True)
    assert again["changed"] == again["files_changed"] == again["pairs_removed"] == 0
    assert contents(repo.root) == applied


def test_mapping_preserves_each_reason_and_counts_each_removed_pair_once(database):
    repo = database
    reasons = {DROP: "partial_orf1_5prime", KEEP: "partial_orf1_3prime"}
    result = cleanup(repo.root, reasons, apply=True)
    assert result["changed"] == 2 and result["pairs_removed"] == 5
    assert len(pairs(repo)) == 1
    entries = registry.parse(repo.history.read_bytes())
    for key, reason in reasons.items():
        assert reason in entries[key].reason.split("|")
        assert entries[key].status == "excluded" and not entries[key].in_database
    assert not list((repo.root / "candidates" / G / "sequences").glob("*.fasta"))


def test_damaged_identity_page_prevents_partial_writes(database):
    repo = database
    page = repo.root / "identities" / G / "pairs-00000.tsv"
    page.write_bytes(page.read_bytes() + b"corrupt\n")
    commit(repo.root)
    before = contents(repo.root)
    with pytest.raises(ValueError):
        cleanup(repo.root, [DROP], apply=True)
    assert contents(repo.root) == before


def test_unclassified_review_only_record_and_version_history(database):
    from scanellome_db.candidate_cycle import _persist_unclassified
    from scanellome_db.config import UNCLASSIFIED
    from scanellome_db.screening.host_review import remember_versions

    repo = database
    held = "XY940004"
    entries = registry.parse(repo.history.read_bytes())
    entries[held] = registry.Entry("review", "no_hit", False, False, "apply")
    repo.history.write_bytes(registry.encode(entries))
    registry.refresh_json(repo.src)
    observation = dict(accession=held, sequence=sequence(7), reasons=["no_hit"], origin="b" * 64)
    _persist_unclassified(repo, [observation], {held + ".1": dict(source_host="NA", country="NA", collection_date="NA")})
    folder = repo.root / "candidates" / UNCLASSIFIED
    ledger = json.loads((folder / "review.json").read_bytes())
    remember_versions(ledger, {"searches": {UNCLASSIFIED: {"all": {"ids": [held + ".1", held + ".2"]}}}})
    assert held in ledger["observed_versions"]
    (folder / "review.json").write_bytes(json_bytes(ledger))
    commit(repo.root)
    baseline = contents(repo.root / "candidates" / G)
    result = cleanup(repo.root, held, reason="partial_orf1_both", apply=True, evidence={held: "NCBI=" + held + ".2"})
    assert result["changed"] == 1 and result["genera"] == [UNCLASSIFIED] and result["pairs_removed"] == 0
    assert contents(repo.root / "candidates" / G) == baseline
    assert not any(held.encode() in data for data in contents(folder).values())
    assert not list((folder / "sequences").glob("*.fasta"))
    entry = registry.parse(repo.history.read_bytes())[held]
    assert entry.status == "excluded" and not entry.in_database
    assert "NCBI=" + held + ".2" in entry.source.split("|")


def test_evidence_version_must_match_local_sample(database):
    before = contents(database.root)
    with pytest.raises(ValueError, match="version"):
        cleanup(database.root, [DROP], evidence={DROP: "NCBI=" + DROP + ".3"}, apply=True)
    assert contents(database.root) == before


@pytest.mark.parametrize("name,header,key", [
    ("ictv_exemplars.tsv", "accession", DROP),
    ("external_orf1/manifest.tsv", "accession_version", DROP + ".1"),
])
def test_protect_reference_also_listed_in_review(database, name, header, key):
    path = database.root / "config" / name
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(header + "\n" + key + "\n")
    before = contents(database.root)
    with pytest.raises(ValueError, match="Protected representatives"):
        cleanup(database.root, [KEEP, DROP], apply=True)
    assert contents(database.root) == before
