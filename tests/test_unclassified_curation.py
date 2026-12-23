"""Unclassified decisions belong to accessions, including identical ORF1 sequences."""

import json
from uuid import uuid4

import pytest

from scanellome_db import registry
from scanellome_db import unclassified_curation as review
from scanellome_db.align import METHOD
from scanellome_db.candidate_cycle import _persist_unclassified
from scanellome_db.candidate_state import json_bytes, sha
from scanellome_db.core import accession, records
from scanellome_db.metadata import fields
from scanellome_db.unclassified import PREFIX, SOURCES, local_reader
from scanellome_db.unclassified_view import genus_hint_text, render


FIRST, SECOND = IDS = ("XY123456", "XY123457")
ALPHA = "Alphatorquevirus"
BETA = "Betatorquevirus"
WAW = "Wawtorquevirus"
ORF = "ATGCAATAA"
REV = "1" * 40
DATE = "2026-12-23T12:00:00Z"
SPECIES = dict(genus=BETA, group="A", species="Sp_test1", provisional_species=True)


@pytest.fixture
def pair(repo):
    entries = {key: registry.Entry("review", "no_hit", False, False, "apply") for key in IDS}
    (repo.src / "accessions.tsv").write_bytes(registry.encode(entries))
    observations, samples, hints = [], {}, {}
    for key in IDS:
        version = key + ".1"
        for kind, seq, name in [("download", "AAA" + ORF, version), ("orf1", ORF, key)]:
            observations.append(dict(accession=key, kind=kind, sequence=seq, header=name,
                                     reasons=["no_hit"], origin="a" * 64))
        samples[version] = dict(source_host="Original host", country="Test", collection_date="2024", isolate=key)
        hints[key] = dict(sequence_sha256=sha(ORF.encode()), version=version, candidate=ALPHA,
                          genus=ALPHA, method="clade", group="NA", reference_count=3)
    _persist_unclassified(repo, observations, samples)
    (repo.root / review.GUIDES).write_bytes(json_bytes(hints))
    return repo.root


def inventory(root):
    rows, context = review.inventory(local_reader(root), REV)
    return {r["accession"]: r for r in rows}, context


def request(root, action="save", keys=IDS, **changes):
    rows, context = inventory(root)
    edits = []
    for key in keys:
        edit = dict(accession=key, action=action, reason="Manual check", token=rows[key]["token"])
        if action == "save":
            edit["value"] = dict(genus="", group="", species="", metadata={}, note="",
                                 provisional_genus=False, provisional_species=False) | changes
        edits.append(edit)
    return dict(schema=review.SCHEMA, request_id=str(uuid4()), release=context["release"],
                revision=REV, edits=edits)


def apply(root, payload):
    return review.apply_request(root, payload, "reviewer", DATE)


def snapshot(root):
    return {p.relative_to(root): p.read_bytes() for p in root.rglob("*") if p.is_file()}


def reject(root, payload, message=None):
    before = snapshot(root)
    with pytest.raises(ValueError, match=message):
        apply(root, payload)
    assert snapshot(root) == before


def projected(root, genus, folder="by_genus"):
    path = root / review.BASE / folder / (genus + ".fasta")
    return path.read_bytes() if path.exists() else b""


def fasta(data):
    items = records(data.decode())
    assert all(seq == ORF for _, seq in items)
    assert len({accession(h) for h, _ in items}) == len(items)
    return {accession(h): fields(h) for h, _ in items}


def test_provisional_placement_does_not_assign_species_or_merge_accessions(pair):
    rows, context = inventory(pair)
    assert set(rows) == set(IDS)
    assert rows[FIRST]["duplicates"] == [SECOND] and rows[SECOND]["duplicates"] == [FIRST]
    assert rows[FIRST]["token"] != rows[SECOND]["token"]
    assert WAW in context["genera"] and WAW not in context["catalogue"]
    assert ALPHA in context["catalogue"] and BETA in context["catalogue"]
    for row in rows.values():
        assert row["nt"] == ORF and row["aa"] == "MQ"
        assert row["current"]["status"] == "open"
        assert not row["current"]["species"] and not row["current"]["genus"]
        assert review.destination(row) == ALPHA
    assert not review.unassigned_fasta(rows.values())
    alpha = fasta(review.automatic_fasta(pair, ALPHA))
    assert set(alpha) == set(IDS)
    assert all(a["GROUP"] == "n/a" and a["SPECIES"] == "Unclassified" for a in alpha.values())
    assert not review.owned(pair)


def test_bulk_transfer_idempotence_undo_and_metadata_provenance(pair):
    ledger = (pair / PREFIX / "review.json").read_bytes()
    body = request(pair, **SPECIES, metadata={"host": "Corrected host"}, note="Proposed name")
    assert apply(pair, body) == [ALPHA, BETA]
    first_save = snapshot(pair)
    assert apply(pair, body) == [ALPHA, BETA]
    assert snapshot(pair) == first_save
    reject(pair, dict(body, revision="a" * 40), "already used")
    assert (pair / PREFIX / "review.json").read_bytes() == ledger
    assert set(review.owned(pair)) == set(IDS)
    assert not review.automatic_fasta(pair, ALPHA)
    beta = fasta(projected(pair, BETA))
    assert set(beta) == set(IDS)
    for hdr in beta.values():
        assert hdr["GENUS"] == BETA and hdr["GROUP"] == "A"
        assert hdr["HOST"] == "Corrected_host" and hdr["ICTV"] == "False"
        assert hdr["SPECIES"] == "Unclassified-Sp_test1"
    rows, context = inventory(pair)
    assert context["receipts"][body["request_id"]]["status"] == "applied"
    for row in rows.values():
        assert row["original"]["host"] == "Original host"
        assert row["current"]["metadata"] == {"host": "Corrected host"}
        assert row["current"]["status"] == "resolved"
        event, = row["history"]
        assert event["actor"] == "reviewer" and event["date"] == DATE
        assert event["reason"] == "Manual check" and event["after"] == row["current"]
    assert apply(pair, request(pair, "undo", [FIRST])) == [ALPHA, BETA]
    rows, _ = inventory(pair)
    assert review.destination(rows[FIRST]) == ALPHA and review.destination(rows[SECOND]) == BETA
    assert rows[FIRST]["current"] == rows[FIRST]["history"][0]["before"]
    assert rows[FIRST]["history"][-1]["action"] == "undo"
    assert set(fasta(projected(pair, BETA))) == {SECOND}
    assert set(fasta(projected(pair, ALPHA) + review.automatic_fasta(pair, ALPHA))) == {FIRST}


def test_one_stale_record_cancels_batch_but_independent_edits_survive(pair):
    old = request(pair, **SPECIES)
    independent = request(pair, keys=[FIRST], genus=BETA)
    apply(pair, request(pair, "defer", [SECOND]))
    reject(pair, old, "Record changed")
    rows, _ = inventory(pair)
    assert not rows[FIRST]["history"] and rows[SECOND]["current"]["status"] == "deferred"
    apply(pair, independent)
    rows, _ = inventory(pair)
    assert rows[FIRST]["current"]["status"] == "open" and review.destination(rows[FIRST]) == BETA
    assert set(fasta(projected(pair, BETA))) == {FIRST}


@pytest.mark.parametrize("action,status,reason", [
    ("exclude", "excluded", "manual_withdrawal"),
    ("defer", "deferred", "manual_review"),
])
def test_withdrawal_and_restore_keep_the_prior_classification(pair, action, status, reason):
    apply(pair, request(pair, **SPECIES))
    before, _ = inventory(pair)
    assert apply(pair, request(pair, action)) == [BETA]
    rows, _ = inventory(pair)
    assert all(row["current"]["status"] == status and not review.destination(row) for row in rows.values())
    assert not projected(pair, BETA)
    if action == "exclude":
        assert not review.unassigned_fasta(rows.values())
        reject(pair, request(pair, **SPECIES), "Restore")
    raw = (pair / "src/accessions.tsv").read_bytes()
    assert (pair / "src/accessions.json").read_bytes() == registry.json_bytes(raw)
    assert registry.parse(raw)[FIRST] == registry.Entry(status, reason, False, False, "unclassified_curation")
    assert apply(pair, request(pair, "restore")) == [BETA]
    after, _ = inventory(pair)
    assert all(after[key]["current"] == before[key]["current"] for key in IDS)
    assert set(fasta(projected(pair, BETA))) == set(IDS)


def test_no_genus_keeps_a_partial_decision_open_without_reapplying_the_hint(pair):
    apply(pair, request(pair, **SPECIES))
    assert apply(pair, request(pair, group="A", species="Sp_test1", provisional_species=True)) == [BETA]
    rows, _ = inventory(pair)
    assert all(row["current"]["status"] == "open" and not review.destination(row) for row in rows.values())
    assert not projected(pair, BETA) and not review.automatic_fasta(pair, ALPHA)
    assert set(fasta(review.unassigned_fasta(rows.values()))) == set(IDS)


def test_external_then_provisional_genus_uses_separate_fastas(pair):
    assert apply(pair, request(pair, genus=WAW, species=WAW + "_crice1")) == [ALPHA]
    external = fasta(projected(pair, WAW, "external_genera"))
    assert set(external) == set(IDS) and external[FIRST]["GENUS"] == WAW
    assert not projected(pair, WAW)
    new = "Genus_test1"
    assert apply(pair, request(pair, genus=new, provisional_genus=True,
                               species="Sp_test2", provisional_species=True)) == []
    assert not projected(pair, WAW, "external_genera") and not projected(pair, new)
    proposed = fasta(projected(pair, new, "provisional"))
    assert set(proposed) == set(IDS) and proposed[SECOND]["GENUS"] == new


def test_external_genus_refuses_partial_record_without_exporting_the_other(pair):
    (pair / SOURCES).write_text(
        "accession_version\tstudy_label\treported_genus\tdoi\tgenbank_orf1_nt\tpartial\n"
        f"{SECOND}.1\tTest\t{WAW}\t10.1234/test\t9\t1\n")
    reject(pair, request(pair, genus=WAW), "complete ORF1")


@pytest.mark.parametrize("field,bad", [("version", FIRST + ".2"), ("sequence_sha256", "b" * 64)])
def test_stale_guide_is_ignored_for_that_record_only(pair, field, bad):
    path = pair / review.GUIDES
    data = json.loads(path.read_bytes())
    data[FIRST][field] = bad
    path.write_bytes(json_bytes(data))
    rows, _ = inventory(pair)
    assert not rows[FIRST]["genus_hint"] and not review.destination(rows[FIRST])
    assert set(fasta(review.automatic_fasta(pair, ALPHA))) == {SECOND}
    assert set(fasta(review.unassigned_fasta(rows.values()))) == {FIRST}


@pytest.mark.parametrize("ledger", [False, True])
def test_review_hides_legacy_scores_without_changing_placement_or_draft_token(pair, ledger):
    path = pair / review.GUIDES
    hints = json.loads(path.read_bytes())
    legacy = [dict(reference="OLD1", identity=58.17),
              dict(reference="OLD2", identity=55.28, identity_method="other")]
    current = dict(reference="NEW1", identity=60.12, identity_method=METHOD["revision"])
    hints[FIRST].update(identities=legacy, nt=dict(nearest="OLD1"), aa=dict(anchors=["OLD2"]))
    hints[SECOND]["identities"] = legacy + [current]
    if ledger:
        path = pair / PREFIX / "review.json"
        data = json.loads(path.read_bytes())
        for entry in data["records"].values():
            if "orf1" in entry["kinds"]:
                entry["genus_hint"] = hints[entry["accession"]]
    else:
        data = hints
    path.write_bytes(json_bytes(data))
    rows, context = inventory(pair)
    first, second = rows[FIRST], rows[SECOND]
    assert first["identities"] == first["genus_hint"]["identities"] == []
    assert first["genus_hint"]["identity_refresh_pending"] is True
    assert second["identities"] == second["genus_hint"]["identities"] == [current]
    assert first["genus_hint"]["nt"] == hints[FIRST]["nt"]
    assert first["genus_hint"]["aa"] == hints[FIRST]["aa"]
    assert review.destination(first) == ALPHA and not first["current"]["species"]
    original = dict(first, genus_hint=hints[FIRST], identities=legacy)
    token = sha(json_bytes({k: v for k, v in original.items() if k not in ("tree", "aa", "nt", "token")}))
    assert first["token"] == token
    html = render(list(rows.values()), context=context)
    assert "58.17" not in html and "55.28" not in html and "60.12" in html
    assert "sequence identity agree" not in genus_hint_text(dict(hints[FIRST], method="clade_and_identity"))
    assert apply(pair, request(pair, keys=[FIRST], **SPECIES)) == [ALPHA, BETA]
    after, _ = inventory(pair)
    assert review.destination(after[FIRST]) == BETA
    assert after[FIRST]["current"]["species"] == SPECIES["species"]
    assert json.loads(path.read_bytes()) == data


@pytest.mark.parametrize("invalid", [
    {"genus": "../untrusted"}, {"genus": "NotListed"}, {"genus": ALPHA, "provisional_genus": True},
    {"genus": ALPHA, "group": "ZZ"}, {"genus": BETA, "species": ALPHA + "_homin1"},
    {"species": BETA + "_homini1", "provisional_species": True}, {"provisional_species": 1},
    {"metadata": {"unknown": "test"}}, {"metadata": {"name": "a" * 201}}, {"note": "a" * 1001},
    {"note": "bad\x00value"}, {"status": "resolved"},
])
def test_invalid_second_edit_leaves_no_partial_changes(pair, invalid):
    body = request(pair, genus=BETA)
    body["edits"][1]["value"].update(invalid)
    reject(pair, body)


def test_duplicate_accessions_and_conflicting_provisional_names_are_atomic(pair):
    body = request(pair, **SPECIES)
    reject(pair, dict(body, edits=[body["edits"][0]] * 2), "Duplicate")
    body["edits"][1]["value"]["genus"] = ALPHA
    reject(pair, body, "two genera")
    body["edits"][1]["reason"] = " "
    reject(pair, body, "reason")
    reject(pair, request(pair, "undo"), "No decision")
    reject(pair, request(pair, "restore"), "Only excluded")


def test_tree_overlay_links_do_not_invalidate_tokens_or_grant_ownership(pair):
    original, _ = inventory(pair)
    folder = pair / "candidates" / ALPHA
    folder.mkdir()
    (folder / "all_sequences.fasta").write_bytes(review.automatic_fasta(pair, ALPHA))
    (folder / "tree_snapshot.json").write_bytes(json_bytes({"curation_overlay": list(IDS)}))
    projected_rows, _ = inventory(pair)
    for key in IDS:
        assert projected_rows[key]["tree"] == "alphatorquevirus.html"
        assert projected_rows[key]["token"] == original[key]["token"]
        assert "Protected accession" not in projected_rows[key]["flags"]
    (folder / "tree_snapshot.json").write_bytes(json_bytes({"curation_overlay": [FIRST]}))
    current, _ = inventory(pair)
    assert not current[SECOND]["tree"] and "Protected accession" in current[SECOND]["flags"]
    reject(pair, request(pair, "exclude"), "protected accession")


def test_manual_projection_mismatch_prevents_overwriting_local_edits(pair):
    apply(pair, request(pair, **SPECIES))
    target = pair / review.BASE / "by_genus" / (BETA + ".fasta")
    target.write_bytes(target.read_bytes() + b"\n")
    reject(pair, request(pair, "exclude"), "outside the registry")


def test_metadata_only_edits_keep_the_predicted_tree_without_assigning_a_genus(pair):
    body = request(pair, note="inspect on tree", metadata={"host": "Corrected host"})
    for edit in body["edits"]:
        edit["keep_projection"] = True
    assert apply(pair, body) == [ALPHA]
    rows, _ = inventory(pair)
    assert all(r["current"]["auto_projection"] and not r["current"]["genus"] for r in rows.values())
    assert all(review.destination(r) == ALPHA for r in rows.values())
    assert not review.automatic_fasta(pair, ALPHA)
    assert set(fasta(projected(pair, ALPHA))) == set(IDS)
    assert not review.unassigned_fasta(rows.values())
    forced = request(pair, genus=BETA)
    forced["edits"][0]["keep_projection"] = True
    reject(pair, forced, "automatic genus")
    apply(pair, request(pair, genus=ALPHA))
    rows, _ = inventory(pair)
    assert all(r["current"]["genus"] == ALPHA and r["current"]["status"] == "open" for r in rows.values())
    assert set(fasta(projected(pair, ALPHA))) == set(IDS)
    apply(pair, request(pair))
    assert not projected(pair, ALPHA)
    assert set(fasta(review.unassigned_fasta(inventory(pair)[0].values()))) == set(IDS)
