import json
import shutil
from types import SimpleNamespace

import pytest

from scanellome_db import acquisition, pipeline
from scanellome_db.auto_start import first_atg, resolve_start
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.genus_queue import automatic_partial
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import migrate_bytes, parse, refresh_json
from test_candidate_cycle import registered

G = "Hetorquevirus"
S = G + "-hominid1"
A = "XY123456"
T = "ATG" + "CAA" * 598 + "TAA"
Q = "ACGCAA" + T
P = CurationPolicy()
HIT = {S: (96, "AC000003", 96, 100)}
DECISION = (HIT, S, "single_species", [], [])


def test_complete_preserves_first_in_frame_and_minimum():
    assert first_atg(Q, A, P) == (6, "")
    assert first_atg("ACGATG" + T, A, P) == (3, "")
    for bad in ("ACG" + T[3:], Q[:-3], "ACG" + T[:-6] + "TAA",
                "ACG" + T[:60] + "TGA" + T[60:]):
        assert first_atg(bad, A, P)[0] is None
    assert first_atg(Q[:60] + "NNN" + Q[63:], A, P)[1] == "start_quality_failed"


def test_exceptions_and_recheck():
    c = SimpleNamespace(refs=SimpleNamespace(species_genus={S: G}))
    result = resolve_start(c, DECISION, A, Q, G, P, {(G + "_hominid1", "ACG")}, {})
    assert result == (DECISION, Q, "")
    c.forget = lambda key: None
    c.decide = lambda key, seq, g: DECISION
    assert resolve_start(c, DECISION, A, Q, G, P, set(), {})[1:] == (T, "")
    c.decide = lambda key, seq, g: ({}, None, "no_hit", [], [])
    assert resolve_start(c, DECISION, A, Q, G, P, set(), {})[1:] == (Q, "start_assignment_changed")
    ambiguous = (HIT | {"other": (90, "Y", 90, 100)}, S, "single_species", [], [])
    assert resolve_start(c, ambiguous, A, Q, G, P, set(), {}) == (ambiguous, Q, "")


def test_manual_exclusions_are_not_retryable():
    row = dict(status="rejected", kinds=["download"], reasons=["partial_orf1_5prime"],
               registry_status_at_hold="excluded",
               resolution={"registry_source":"apply","registry_reason":"partial_orf1_5prime"})
    assert automatic_partial(row)
    assert not automatic_partial(dict(row, resolution={"action":"exclude"}))
    assert not automatic_partial(dict(row, kinds=["orf1"]))


@pytest.mark.parametrize("valid", [True, False, None])
def test_partial_cycle(registered, tmp_path, monkeypatch, valid):
    from scanellome_db import candidate_cycle as cycle
    from scanellome_db.registry import Entry, encode
    from scanellome_db.candidate_state import install_candidate, observe_review, snapshot_files
    if not shutil.which("cd-hit-est"):
        pytest.skip("CD-HIT unavailable")
    repo = registered
    refresh_json(repo.src)
    candidate_cycle(repo, [G], tmp_path / "initial", refresh_only=True)
    before = load_candidate(repo, G)
    records = parse(repo.history.read_bytes())
    reason = "partial_orf1_5prime"
    records[A] = Entry("excluded", reason, False, False, "apply")
    repo.history.write_bytes(encode(records))
    refresh_json(repo.src)
    seq = Q if valid else "ACG" + T[3:]
    original = "CC" + seq + "AA"
    ledger = json.loads(before["files"]["review.json"])
    saved = {}
    key = observe_review(ledger, saved, accession=A, sequence=original, reasons=[reason],
                         origin="first", header=A+".1", kind="download")
    ledger["records"][key].update(status="rejected", registry_status_at_hold="excluded",
                                 resolution=dict(registry_source="apply", registry_reason=reason))
    files, _ = snapshot_files(repo, G, before["files"]["representatives.fasta"],
        json.loads(before["files"]["members.json"]), ledger, saved,
        version=before["state"]["target_version"], counts=before["state"]["counts"], previous=before)
    install_candidate(repo, G, files, expected_state_hash=before["state_sha256"])
    assert CurationPolicy.load(repo.curation).genus_queue[A] == G

    class Client:
        def search(self, genus, term):
            ids = [] if "[PROP]" in term else [A+".1"]
            return ids, dict(count=len(ids), query_translation=term)

    def fetch(client, ids, *, annotations, samples):
        for k in ids:
            annotations[k] = ("excluded", reason, "<1..1800")
            samples[k] = dict(source_host="Homo sapiens", collection_date="NA", country="NA")
        return {k: original for k in ids}, {k: "Homo_sapiens" for k in ids}

    def extract(rows, src, dest, threads):
        assert rows == [(A+".1", original)]
        if valid is None:
            write_fasta(dest/"ORF1_candidates.fasta", [])
            return [], [(A, "no_complete_ORF", 0)]
        write_fasta(dest/"ORF1_candidates.fasta", [(A, seq)])
        return [(A, seq)], []

    monkeypatch.setattr(acquisition, "fetch", fetch)
    monkeypatch.setattr(pipeline, "extract_orfs", extract)
    monkeypatch.setattr(cycle, "collect", lambda *a, **k: acquisition.collect(*a, client=Client(), **k))
    for stage in ("prepare", "classify", "assemble"):
        result = candidate_cycle(repo, [G], tmp_path / "run", ci_stage=stage, threads=1)
    assert result["status"] == "ready", result
    new = load_candidate(repo, G)
    entry = parse(repo.history.read_bytes())[A]
    history = json.loads(new["files"]["review.json"])["records"]
    assert history[key]["metadata_only"] and not history[key]["sequence_file"]
    assert history[key]["headers"] == [A + ".1"]
    assert "sequences/" + history[key]["sequence_sha256"] + ".fasta" not in new["files"]
    if valid:
        assert entry.status == "integrated"
        assert history[key]["status"] == "superseded"
        path, = repo.src.glob("db_He*/*/"+A+"*.fasta")
        assert read_fasta(path)[0][1] == T
    else:
        assert entry.status == "review"
        assert history[key]["status"] == "open"
        from scanellome_db.review_removal import eligible_removals
        expected = reason + "+no_complete_ORF" if valid is None else "start_no_complete_atg"
        assert history[key]["reasons"] == [expected]
        assert A in eligible_removals(G, new).values()
        if valid is None:
            from scanellome_db.review_edit import eligible_corrections
            from scanellome_db.review_reasons import eligible_rechecks
            from scanellome_db.candidate_pages import render_review
            assert key not in eligible_rechecks(G, new)
            assert key not in eligible_corrections(G, new, allow_missing_host=True)
            page = render_review(G, new)
            assert "Source metadata only" in page and f'data-remove="{key}"' in page
        assert history[key]["prior_holds"][0]["reasons"] == [reason]
        assert A.encode() not in new["files"]["all_sequences.fasta"]
    assert A not in CurationPolicy.load(repo.curation).genus_queue


@pytest.mark.parametrize("new_exception", [False, True])
@pytest.mark.parametrize("version", ["2026.1", "2026.2"])
def test_stored_candidates_two_commits_and_review(repo, tmp_path, new_exception, version):
    if not shutil.which("cd-hit-est"):
        pytest.skip("CD-HIT unavailable")
    from scanellome_db.review_removal import eligible_removals
    from scanellome_db.start_revision import source_file
    from scanellome_db.candidate_state import review_key
    ref = repo.src / "db_Hetorquevirus-NA" / S
    invalid = "ACG" + T[3:]
    if version == "2026.2":
        published = next(repo.fasta.glob(G + "_*.fasta"))
        header, seq = read_fasta(published)[0]
        write_fasta(published, [(header.replace("GENOTYPE=n/a", "GENOTYPE=G1"), seq)])
        write_fasta(ref / "XY123458.fasta", [("XY123458", seq)])
    for acc, sequence in [(A, Q), ("XY123457", invalid)]:
        write_fasta(ref / (acc + ".fasta"), [(acc, sequence)])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    refresh_json(repo.src)
    candidate_cycle(repo, [G], tmp_path / "init", refresh_only=True)
    baseline = next(repo.fasta.glob(G+"_*.fasta")).read_bytes()
    empty = tmp_path / "empty.fa"
    empty.write_text("")
    acquisition.import_fasta(repo, G, empty, tmp_path / "snapshot", orf1=True)
    def advance(n):
        result = candidate_cycle(repo, [G], tmp_path / ("step" + str(n)),
                                 input=tmp_path / "snapshot", version=version, threads=1)
        assert result["status"] == "ready", result
        export = tmp_path / ("step" + str(n)) / "representatives" / G
        summary = json.loads((export / "run.json").read_bytes())["summary"]
        assert (export / "member_links.tsv").exists() == (version == "2026.2")
        assert ("member_comparisons" in summary) == (version == "2026.2")
        candidate = load_candidate(repo, G)
        if version == "2026.2":
            ledger = json.loads(candidate["files"]["annotations.json"])
            assert ledger["inherited"]["XY123458"]["value"] == "G1"
        return candidate
    first = advance(1)
    assert source_file(repo, G, A)[2] == Q
    assert json.loads(first["files"]["review.json"])["start_revisions"][A][0]["start_nt"] == 7
    assert eligible_removals(G, first)[review_key("XY123457", invalid)] == "XY123457"
    if new_exception:
        config = repo.root / "config" / "alternative_starts.tsv"
        config.parent.mkdir(exist_ok=True)
        config.write_text("species\tcodon\tsource\n" + G + "_hominid1\tACG\ttest\n")
    second = advance(2)
    if new_exception:
        assert source_file(repo, G, A)[2] == Q
        item = json.loads(second["files"]["review.json"])["start_revisions"][A][0]
        assert item["status"] == "review" and item["reason"] == "start_exception_added"
        return
    assert source_file(repo, G, A)[2] == T
    assert source_file(repo, G, "XY123457")[2] == invalid
    assert json.loads(second["files"]["members.json"])["XY123457"]["status"] == "review"
    assert json.loads(second["files"]["review.json"])["start_revisions"][A][0]["status"] == "accepted"
    assert next(repo.fasta.glob(G+"_*.fasta")).read_bytes() == baseline
    assert advance(3)["state_sha256"] == second["state_sha256"]
