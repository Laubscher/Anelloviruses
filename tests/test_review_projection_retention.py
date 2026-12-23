"""An automatic species review stays editable without becoming a new retry."""

import json

import pytest

from scanellome_db import genus_overlay, unclassified_curation as curation
from scanellome_db.candidate_cycle import _persist_unclassified
from scanellome_db.candidate_state import json_bytes, sha
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.genus_queue import retry_destinations
from scanellome_db.registry import Entry, encode, parse
from scanellome_db.review_reasons import _cases
from scanellome_db.unclassified import PREFIX, export, local_reader
from test_unclassified_candidates import ACC, SEQ, pending
from test_unclassified_curation import apply, inventory, request


HE = GENERA["he"]
LABELS = [HE + "-homin1", HE + "-homin2"]


def retry(repo, reason, status="no_signal"):
    assert retry_destinations(repo.root, parse(repo.history.read_bytes())) == {ACC: UNCLASSIFIED}
    repo.history.write_bytes(encode({ACC: Entry("review", reason, False, False, "apply")}))
    digest = sha(SEQ.encode())
    orf = dict(accession=ACC, sequence=SEQ, kind="orf1", reasons=[reason], header=ACC, origin="b" * 64)
    download = dict(orf, sequence="AAA" + SEQ, kind="download", header=ACC + ".1")
    if reason == "multiple_species":
        orf["recombination"] = dict(sequence_sha256=digest, species=LABELS, status=status)
    _persist_unclassified(repo, [download, orf], retries={ACC})
    hint = dict(genus=HE, candidate=HE, method="clade", version=ACC + ".1", sequence_sha256=digest)
    (repo.root / curation.GUIDES).write_bytes(json_bytes({ACC: hint}))
    assert not retry_destinations(repo.root, parse(repo.history.read_bytes()))


@pytest.mark.parametrize("reason,status", [("exactly_69", None), ("multiple_species", "signal"),
                                           ("multiple_species", "no_signal"), ("multiple_species", "incomplete")])
def test_retry_keeps_one_editable_projection_and_its_original_hold(pending, reason, status, monkeypatch):
    repo = pending
    stale = request(repo.root, keys=[ACC], genus=HE)
    retry(repo, reason, status)
    ledger = repo.root / PREFIX / "review.json"
    before = ledger.read_bytes()
    data = json.loads(before)
    (_, _, orf, _), = _cases(data, species_reviews=True)
    assert orf["prior_holds"][-1]["reasons"] == ["no_hit"]
    assert bool(list(_cases(data))) == (reason == "exactly_69")
    rows, _ = inventory(repo.root)
    assert rows[ACC]["review_reason"] == reason and rows[ACC]["current"]["status"] == "open"
    if status:
        assert rows[ACC]["recombination"] == orf["recombination"]
    with pytest.raises(ValueError, match="Record changed"):
        apply(repo.root, stale)

    # Test the projection itself, independently of the clustering engine.
    monkeypatch.setattr(genus_overlay, "assign", lambda rows, added, *args, **kw: {k: k for k in added})
    base = {"all_sequences.fasta": b"", "tree_snapshot.json": json_bytes(dict(sha256=sha(b""), representatives=[]))}
    projected, n = genus_overlay.apply_overlay(repo, HE, base, 0)
    assert n == 1 and b"SPECIES=Unclassified," in projected["all_sequences.fasta"]
    assert json.loads(projected["tree_snapshot.json"])["curation_overlay"] == [ACC]
    assert genus_overlay.apply_overlay(repo, HE, projected, n) == (projected, n)

    apply(repo.root, request(repo.root, keys=[ACC], genus=HE, note="Inspect later"))
    assert not curation.automatic_fasta(repo.root, HE)
    assert genus_overlay.apply_overlay(repo, HE, projected, n) == (projected, n)
    apply(repo.root, request(repo.root, "exclude", [ACC]))
    assert genus_overlay.apply_overlay(repo, HE, projected, n)[1] == 0
    apply(repo.root, request(repo.root, "restore", [ACC]))
    assert genus_overlay.apply_overlay(repo, HE, base, 0) == (projected, n)
    assert inventory(repo.root)[0][ACC]["review_reason"] == reason
    assert ledger.read_bytes() == before
    assert not retry_destinations(repo.root, parse(repo.history.read_bytes()))


@pytest.mark.parametrize("change", ["missing", "wrong_hash", "bad_status", "duplicate_species",
                                     "screen_on_download", "mixed", "extra", "competing", "monitor", "registry"])
def test_invalid_or_competing_species_evidence_never_grants_curation(pending, change):
    repo = pending
    retry(repo, "multiple_species")
    path = repo.root / PREFIX / "review.json"
    review = json.loads(path.read_bytes())
    by_kind = {row["kinds"][0]: row for row in review["records"].values()}
    orf, download = by_kind["orf1"], by_kind["download"]
    screen = orf["recombination"]
    if change == "missing":
        orf.pop("recombination")
    elif change == "wrong_hash":
        screen["sequence_sha256"] = "f" * 64
    elif change == "bad_status":
        screen["status"] = "unverified"
    elif change == "duplicate_species":
        screen["species"] = [LABELS[0]] * 2
    elif change == "screen_on_download":
        download["recombination"] = screen
    elif change == "mixed":
        download["reasons"] = ["exactly_69"]
    elif change == "extra":
        review["records"]["extra"] = orf
    elif change == "competing":
        other = repo.root / "candidates" / HE / "review.json"
        other.parent.mkdir()
        other.write_bytes(json_bytes(dict(review, genus=HE)))
    elif change == "monitor":
        review["monitored"] = {ACC: {}}
    else:
        repo.history.write_bytes(encode({ACC: Entry("review", "exactly_69", False, False, "apply")}))
    path.write_bytes(json_bytes(review))
    assert export(local_reader(repo.root)) == ([], b"")
    assert not curation.automatic_fasta(repo.root, HE)


def test_threshold_hold_cannot_carry_a_recombination_screen(pending):
    retry(pending, "exactly_69")
    path = pending.root / PREFIX / "review.json"
    review = json.loads(path.read_bytes())
    orf = next(row for row in review["records"].values() if row["kinds"] == ["orf1"])
    orf["recombination"] = dict(status="signal", species=LABELS, sequence_sha256=orf["sequence_sha256"])
    path.write_bytes(json_bytes(review))
    assert export(local_reader(pending.root)) == ([], b"")


def test_stale_manual_file_cannot_reintroduce_an_invalid_automatic_hold(pending):
    retry(pending, "multiple_species")
    stale = pending.root / curation.BASE / "by_genus" / (HE + ".fasta")
    stale.parent.mkdir(parents=True)
    stale.write_bytes(curation.automatic_fasta(pending.root, HE))
    path = pending.root / PREFIX / "review.json"
    review = json.loads(path.read_bytes())
    review["withdrawn"] = {ACC: {}}
    path.write_bytes(json_bytes(review))
    base = {"all_sequences.fasta": b"", "tree_snapshot.json": json_bytes(dict(sha256=sha(b""), representatives=[]))}
    tree, n = genus_overlay.apply_overlay(pending, HE, base, 0)
    assert n == 0 and tree["all_sequences.fasta"] == b""
