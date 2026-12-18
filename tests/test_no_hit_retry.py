"""Automatic retries go through normal NCBI selection and transactional apply."""

import json

import pytest

from scanellome_db.acquisition import collect, import_fasta, load_snapshot, select_inputs
from scanellome_db.application import apply_additions, apply_run
from scanellome_db.candidate_state import empty_review, json_bytes, observe_review
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.core import digest
from scanellome_db.pipeline import review
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import Entry, encode, migrate_bytes, parse
from test_partial_collection import Client, COMPLETE, PARTIAL


BETA, GAMMA = GENERA["beta"], GENERA["gamma"]
KEY = "XY100001"
PENDING = Entry("review", "no_hit", False, False, "apply")


def register(repo, **changes):
    rows = parse(migrate_bytes(repo.root))
    rows.update({KEY: PENDING, **changes})
    (repo.src / "accessions.tsv").write_bytes(encode(rows))


def ledger(repo, genus, keys=(KEY,)):
    path = repo.root / "candidates" / genus / "review.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    data = empty_review(genus)
    for key in keys:
        for kind, seq in (("download", "AAAATGCCCTAA"), ("orf1", "ATGCCCTAA")):
            observe_review(data, {}, accession=key, sequence=seq,
                           reasons=["no_hit"], origin="test", kind=kind)
    path.write_bytes(json_bytes(data))
    return path


def test_queued_ids_are_explicitly_requeried_once_in_their_own_genus(repo, tmp_path):
    register(repo, XY100002=PENDING, XY100003=PENDING,
             XY100004=Entry("deferred", "other_genus_hetorquevirus", False, False, "apply"))
    ledger(repo, BETA)
    ledger(repo, UNCLASSIFIED, ["XY100002"])
    ledger(repo, GENERA["he"], ["XY100003"])

    class Search:
        def search(self, genus, term):
            hits = []
            if "[PROP]" not in term:
                if "[ACCN]" in term:
                    hits = [f"XY10000{i}.1" for i in range(1, 5) if f"XY10000{i}[ACCN]" in term]
                elif genus == GAMMA:
                    hits = [KEY + ".1"]  # Overlap from a different search.
            return hits, {"count": len(hits), "query_translation": term}

    info = collect(repo, ["gamma", "unclassified", "he", "beta"], tmp_path / "input",
                   client=Search(), check_only=True)
    policy = CurationPolicy.load(repo.curation)
    assert info["genus_queue"] == {"XY100004": GENERA["he"]}
    assert info["retry_no_hit"] == {KEY: BETA, "XY100002": UNCLASSIFIED, "XY100003": GENERA["he"]}
    work, decisions = select_inputs(repo, info, policy)
    assert work == {GAMMA: [], BETA: [KEY + ".1"], UNCLASSIFIED: ["XY100002.1"],
                    GENERA["he"]: ["XY100003.1", "XY100004.1"]}
    assert decisions == [(GAMMA, KEY + ".1", "skipped", "queued_for_" + BETA)]
    info["retry_no_hit"].clear()
    with pytest.raises(ValueError, match="no_hit queue changed"):
        select_inputs(repo, info, policy)


def test_no_automatic_retry_for_other_or_ambiguous_holds(repo):
    keys = [f"XY1000{i:02d}" for i in range(1, 13)]
    register(repo, **{key: PENDING for key in keys}, XY100013=Entry("excluded", "manual_withdrawal", True, True, "apply"),
             XY100014=Entry("review", "no_hit|manual_review", False, False, "apply"),
             XY100015=Entry("review", "no_hit", False, False, "curator"),
             XY100016=Entry("review", "no_hit", False, True, "apply"),
             XY100017=Entry("review", "no_hit", True, False, "apply"))
    path = ledger(repo, BETA, [f"XY1000{i:02d}" for i in range(1, 18) if i != 12])
    data = json.loads(path.read_bytes())
    data["withdrawn"] = {keys[1]: {}}
    data["start_revisions"] = {keys[2]: [{"status": "pending"}]}
    for row in data["records"].values():
        if "download" not in row["kinds"]:
            continue
        key = row["accession"]
        if key in keys[3:5]:
            row["status"] = "rejected" if key == keys[3] else "validated"
        elif key == keys[5]:
            row["reasons"] = ["partial_orf1_5prime"]
        elif key == keys[6]:
            row["reasons"].append("manual_review")
        elif key == keys[7]:
            row["recombination"] = {}
        elif key == keys[8]:
            row["registry_status_at_hold"] = "excluded"
    for row in data["records"].values():
        if row["accession"] == keys[9]:
            row["status"] = "superseded"
    path.write_bytes(json_bytes(data))
    ledger(repo, GAMMA, [keys[10]])
    assert CurationPolicy.load(repo.curation).retry_no_hit == {KEY: BETA}


@pytest.mark.parametrize("features,status,reason", [
    (PARTIAL, "excluded", "partial_orf1_5prime"),
    (PARTIAL + COMPLETE, "review", "conflicting_orf1_annotations"),
])
def test_retry_obeys_quarantine_and_retires_previous_hold(repo, tmp_path, features, status, reason):
    register(repo)
    ledger(repo, BETA)
    folder, run = tmp_path / "input", tmp_path / "run"
    info = collect(repo, ["beta"], folder, client=Client({KEY + ".1": features}))
    assert info["files"][BETA]["quarantine_count"] == 1
    assert info["files"][BETA]["count"] == 0
    result = review(repo, folder, run, threads=1)
    assert result["retry_no_hit"] == {KEY: BETA}
    assert result["registry_decisions"] == [[KEY, status, reason]]
    assert parse(repo.history.read_bytes())[KEY] == PENDING
    for _ in range(2):
        assert apply_run(repo, run)["applied_sequences"] == 0
    assert parse(repo.history.read_bytes())[KEY] == Entry(status, reason, False, False, "apply")
    assert not CurationPolicy.load(repo.curation).retry_no_hit


def test_local_input_cannot_bypass_genbank_or_manual_policy(repo, tmp_path):
    register(repo)
    ledger(repo, BETA)
    source = tmp_path / "local.fa"
    source.write_text(f">{KEY}\nATGCCCTAA\n")
    folder = tmp_path / "snapshot"
    import_fasta(repo, BETA, source, folder, orf1=True)
    _, work, decisions = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert work == {BETA: []}
    assert decisions == [(BETA, KEY, "review", "no_hit")]


def test_retry_result_is_required_and_cannot_override_new_withdrawal(repo, tmp_path):
    register(repo)
    path = ledger(repo, BETA)
    before = repo.history.read_bytes()
    out = tmp_path / "run"
    out.mkdir()
    with pytest.raises(ValueError, match="Unverified"):
        apply_additions(repo.src, out, digest(repo.history), retry_no_hit={KEY: BETA})
    apply_additions(repo.src, out, digest(repo.history), retry_no_hit={KEY: BETA},
                    registry_decisions=[(KEY, "review", "no_hit")])
    assert repo.history.read_bytes() == before
    review_data = json.loads(path.read_bytes())
    review_data["withdrawn"] = {KEY: {}}
    path.write_bytes(json_bytes(review_data))
    with pytest.raises(ValueError, match="Unverified no_hit"):
        apply_additions(repo.src, out, digest(repo.history), retry_no_hit={KEY: BETA},
                        registry_decisions=[(KEY, "review", "multiple_species")])
    assert repo.history.read_bytes() == before
