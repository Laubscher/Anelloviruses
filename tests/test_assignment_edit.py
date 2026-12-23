import json
import shutil

import pytest

from scanellome_db.candidate_cycle import _build_genus, candidate_cycle
from scanellome_db.candidate_state import json_bytes, load_candidate, observe_review, sha
from scanellome_db.core import read_fasta
from scanellome_db.no_hit import review_sets
from scanellome_db.registry import Entry, encode, migrate_bytes, parse, refresh_json
from scanellome_db.review_edit import correction_host, eligible_corrections, review_host, validate_correction
from scanellome_db.review_removal import eligible_removals
from test_no_hit_review import ACC, GENUS, KEY, QUERY
from test_review_edit import snapshot
from test_review_removal import quality_repo, submit


def make_assignment(repo, folder, reason, *, missing_host=False):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    entries = parse(migrate_bytes(repo.root))
    entries[ACC] = Entry("review", reason, False, False, "apply")
    (repo.src / "accessions.tsv").write_bytes(encode(entries))
    refresh_json(repo.src)
    observations = [
        dict(accession=ACC, sequence=seq, reasons=[reason], kind=kind, origin="a" * 64, header=ACC)
        for kind, seq in [("download", "AAA" + QUERY + "AAA"), ("orf1", QUERY)]
    ]
    samples = {}
    if reason == "multiple_species":
        observations[1]["recombination"] = dict(status="signal", sequence_sha256=sha(QUERY.encode()),
                                               host="Pan_troglodytes", species=[GENUS + "-hominid1", GENUS + "-hominid2"])
        if missing_host:
            observations[1]["recombination"].pop("host")
    elif not missing_host:
        samples[ACC + ".1"] = dict(source_host="Pan troglodytes", country="NA", collection_date="NA")
    _build_genus(repo, GENUS, folder, requested_version="2026.1", threads=1, observations=observations, samples=samples)
    return load_candidate(repo, GENUS)


def correction(bundle):
    return dict(action="correct_orf1", actor="curator", request_id="a"*32, review_id=KEY,
                sequence="ATG" + "CAA" * 595 + "CAG" * 3 + "TAA", sequence_sha256=sha(QUERY.encode()),
                note="Reviewed source", expected_state_sha256=bundle["state_sha256"])


@pytest.mark.parametrize("reason", ["multiple_species", "no_hit"])
def test_assignment_correction(repo, tmp_path, reason):
    before = make_assignment(repo, tmp_path / "initial", reason)
    assert eligible_removals(GENUS, before) == {}
    assert eligible_corrections(GENUS, before) == {KEY: ACC}
    assert review_host(before, ACC) == "Pan_troglodytes"
    request = correction(before)
    assert submit(repo, tmp_path / "apply", request)["status"] == "ready"
    after = load_candidate(repo, GENUS)
    assert eligible_corrections(GENUS, after) == {}
    assert review_sets(GENUS, after, []) == ({}, {})
    old = json.loads(before["files"]["review.json"])
    ledger = json.loads(after["files"]["review.json"])
    decision, = ledger["decisions"]
    assert decision["revised_sha256"] == sha(request["sequence"].encode())
    assert "recombination" not in decision
    assert ledger["records"] == {k: dict(v, status="superseded", resolution=decision)
                                 for k, v in old["records"].items()}
    assert all(after["files"][k] == data for k, data in before["files"].items() if k.startswith("sequences/"))
    path = repo.root / decision["path"]
    assert path.name == ACC + ".Pt.fasta"
    assert read_fasta(path) == [(ACC, request["sequence"])]
    assert not candidate_cycle(repo, [GENUS], tmp_path / "again", refresh_only=True)["changed_files"]


@pytest.mark.parametrize("error", [
    "screen_hash", "host_conflict", "missing_host", "unverified_source", "duplicate", "closed", "unknown"
])
def test_assignment_requires_matching_evidence(repo, tmp_path, error):
    before = make_assignment(repo, tmp_path / "initial", "multiple_species")
    files, state = before["files"], before["state"]
    ledger = json.loads(files["review.json"])
    orf = ledger["records"][KEY]
    source, = [row for row in ledger["records"].values() if "download" in row["kinds"]]
    if error == "screen_hash":
        orf["recombination"]["sequence_sha256"] = "0"*64
    elif error == "host_conflict":
        samples = {ACC + ".1": dict(source_host="Homo sapiens", country="NA", collection_date="NA")}
        files["samples.json"] = json_bytes(samples)
        state["samples_sha256"] = sha(files["samples.json"])
    elif error == "missing_host":
        orf["recombination"].pop("host")
    elif error == "unverified_source":
        assert source["metadata_only"] and source["sequence_file"] == ""
        source["sequence_sha256"] = "0" * 64
    elif error == "duplicate":
        key = observe_review(ledger, files, accession=ACC, sequence=QUERY + "AAA", reasons=["multiple_species"],
                             kind="download", origin="test")
        ledger["records"][key]["registry_status_at_hold"] = "review"
    elif error == "closed":
        orf["status"] = "superseded"
    else:
        source["registry_status_at_hold"] = "excluded"
    files["review.json"] = json_bytes(ledger)
    state["review_sha256"] = sha(files["review.json"])
    assert not eligible_corrections(GENUS, before)


@pytest.mark.parametrize("outcome", ["no_hit", "multiple_species"])
def test_still_unresolved_never_uses_the_previous_screen(repo, tmp_path, monkeypatch, outcome):
    before = make_assignment(repo, tmp_path / "initial", "multiple_species")
    saved = snapshot(repo)
    request = correction(before)

    def unresolved(repo, passing, *args, **kwargs):
        assert passing == [(ACC, request["sequence"], GENUS, ACC)]
        args[-1].append((GENUS, ACC, "review", outcome))
        return set()

    monkeypatch.setattr("scanellome_db.pipeline.classify_batch", unresolved)
    with pytest.raises(ValueError, match="still requires review - " + outcome):
        submit(repo, tmp_path / "edit", request)
    assert snapshot(repo) == saved


@pytest.mark.parametrize("reason", ["multiple_species", "no_hit"])
def test_rejected_correction_restores_history_and_files(repo, tmp_path, monkeypatch, reason):
    before = make_assignment(repo, tmp_path / "initial", reason)
    saved = snapshot(repo)

    def fail(*args):
        current = load_candidate(repo, GENUS)
        assert current["state"]["generation"] == before["state"]["generation"] + 1
        raise ValueError("verification failed")

    monkeypatch.setattr("scanellome_db.candidate_review.verify_decision", fail)
    with pytest.raises(ValueError, match="verification failed"):
        submit(repo, tmp_path / "edit", correction(before))
    assert snapshot(repo) == saved


@pytest.mark.parametrize("seq", ["NNN", "TAA", "TAR", "TRA", "NNNTAR", "ATAA", "A-G", "ACG", "TAGTGA"])
def test_review_set_and_tree_preview_agree(seq):
    from scanellome_db.candidate_state import empty_review
    from scanellome_db.visualization.protein import ORF1Error, translate_preview
    from test_no_hit_inputs import add, bundle

    review, files = empty_review(GENUS), {}
    add(review, files, ACC, seq)
    try:
        translate_preview(seq, ACC)
    except ORF1Error:
        expected = {}
    else:
        expected = {ACC: seq}
    assert review_sets(GENUS, bundle(review, files), []) == (expected, {})


@pytest.mark.parametrize("reason", ["multiple_species", "no_hit"])
def test_curator_can_supply_only_a_missing_host(repo, tmp_path, reason):
    before = make_assignment(repo, tmp_path / "initial", reason, missing_host=True)
    assert eligible_corrections(GENUS, before) == {}
    assert eligible_corrections(GENUS, before, allow_missing_host=True) == {KEY: ACC}
    saved = snapshot(repo)
    request = correction(before)
    with pytest.raises(ValueError, match="verified host"):
        submit(repo, tmp_path / "absent", request)
    assert snapshot(repo) == saved
    request["host"] = "Pan_troglodytes"
    assert submit(repo, tmp_path / "apply", request)["status"] == "ready"
    after = load_candidate(repo, GENUS)
    decision, = json.loads(after["files"]["review.json"])["decisions"]
    assert decision["host"] == request["host"] and decision["path"].endswith(ACC + ".Pt.fasta")


def test_missing_host_quality_case(quality_repo, tmp_path):
    from test_review_edit import correction as quality_correction

    repo, before = quality_repo
    saved = snapshot(repo)
    for acc in ("XY123451", "XY123452"):
        request = dict(quality_correction(before, acc), host="Homo_sapiens")
        with pytest.raises(ValueError, match="recorded host"):
            submit(repo, tmp_path / acc, request)
        assert snapshot(repo) == saved
    request = quality_correction(before, "XY123453")
    assert request["review_id"] not in eligible_corrections(GENUS, before)
    assert request["review_id"] in eligible_corrections(GENUS, before, allow_missing_host=True)
    assert submit(repo, tmp_path / "apply", dict(request, host="Pan_troglodytes"))["status"] == "ready"


@pytest.mark.parametrize("reason", ["multiple_species", "no_hit"])
def test_no_override_of_an_existing_host(repo, tmp_path, reason):
    before = make_assignment(repo, tmp_path / "initial", reason)
    saved = snapshot(repo)
    for host in ("Homo_sapiens", "Pan_troglodytes"):
        with pytest.raises(ValueError, match="recorded host"):
            submit(repo, tmp_path / host, dict(correction(before), host=host))
        assert snapshot(repo) == saved


def test_unverified_or_duplicate_host_cannot_be_supplied(repo, tmp_path):
    before = make_assignment(repo, tmp_path / "initial", "no_hit", missing_host=True)
    for host in (None, [], "NA", "unknown", "Hs", "Homo sapiens", "../host", "", "Unknown_host"):
        with pytest.raises(ValueError):
            request = dict(correction(before), host=host)
            validate_correction(request)
            correction_host(repo, before, ACC, request)
    table = repo.src / "lookUpTable/HOST.csv"
    original = table.read_text()
    for extra in ("Other,Pan_troglodytes", "Pt,Homo_sapiens", "Pt,Pan_troglodytes"):
        table.write_text(original + extra + "\n")
        with pytest.raises(ValueError, match="unique host code"):
            correction_host(repo, before, ACC, {"host": "Pan_troglodytes"})


def test_unknown_is_not_missing(repo, tmp_path):
    before = make_assignment(repo, tmp_path / "initial", "multiple_species")
    ledger = json.loads(before["files"]["review.json"])
    ledger["records"][KEY]["recombination"]["host"] = "unverified"
    before["files"]["review.json"] = json_bytes(ledger)
    before["state"]["review_sha256"] = sha(before["files"]["review.json"])
    assert eligible_corrections(GENUS, before, allow_missing_host=True) == {}
    with pytest.raises(ValueError, match="recorded host"):
        correction_host(repo, before, ACC, {"host": "Pan_troglodytes"})


@pytest.mark.parametrize("historical", ["row", "screen", "original"])
def test_archived_host_does_not_authorize_a_new_choice(repo, tmp_path, historical):
    before = make_assignment(repo, tmp_path / "initial", "no_hit", missing_host=True)
    files = before["files"]
    ledger = json.loads(files["review.json"])
    row = ledger["records"][KEY]
    if historical == "row":
        key = observe_review(ledger, files, accession=ACC, sequence=QUERY + "CCC", reasons=["no_hit"],
                             kind="orf1", origin="test", header=ACC + ",HOST=Pan_troglodytes")
        ledger["records"][key]["status"] = "superseded"
    elif historical == "screen":
        row["prior_screens"] = [{"host": "Pan_troglodytes"}]
    else:
        row["prior_holds"] = [{"headers": [ACC + ",HOST=Pan_troglodytes"]}]
    files["review.json"] = json_bytes(ledger)
    before["state"]["review_sha256"] = sha(files["review.json"])
    assert not eligible_corrections(GENUS, before, allow_missing_host=True)
    with pytest.raises(ValueError, match="recorded host"):
        correction_host(repo, before, ACC, {"host": "Homo_sapiens"})
