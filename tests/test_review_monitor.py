from copy import deepcopy

import pytest

from scanellome_db.candidate_state import empty_review, json_bytes, sha
from scanellome_db.metadata import species_name
from scanellome_db.review_monitor import clear_monitor, register_monitor, update_monitors


GENUS = "Betatorquevirus"
SPECIES = GENUS + "-homini8%12"
ACC = "XX000001"
OTHER = "XX000002"


def snapshot(review, *peers, watched=True):
    members, headers = {}, []
    for row in [*([dict(acc=ACC)] if watched else []), *peers]:
        acc = row["acc"]
        members[acc] = dict(status=row.get("status", "eligible"), representative=row.get("leader", acc),
                            sequence_sha256=row.get("digest", sha(acc.encode())))
        if row.get("pending"):
            members[acc]["pending_representative"] = row["pending"]
        name = species_name(GENUS, row.get("species", SPECIES))
        headers.append(f">{acc},GENUS={GENUS},GROUP=A,SPECIES={name},GENOTYPE=n/a,HOST=NA,ICTV=False\n")
    return {"review.json": json_bytes(review), "members.json": json_bytes(members),
            "all_sequences.fasta": "".join(headers).encode()}


def validate(review, acc):
    key = sha(("id:" + acc).encode())
    review["records"][key] = dict(status="validated", kinds=["orf1"], sequence_sha256=sha(acc.encode()),
                                  accession=acc)
    return key


def setup_watch():
    review = empty_review(GENUS)
    key = validate(review, ACC)
    register_monitor(review, key, SPECIES, snapshot(review, watched=False))
    return review


def test_monitor_tracks_only_new_eligible_peers_in_the_same_species():
    review = setup_watch()
    pending = "XX000012"
    review["records"]["other"] = dict(status="open", accession=pending)
    review["withdrawn"] = {"XX000013": {}}
    review["start_revisions"] = {"XX000014": [{"status": "pending"}]}
    register_monitor(review, validate(review, OTHER), SPECIES, snapshot(review))
    before = snapshot(review, dict(acc="XX000010"))
    after = snapshot(review, dict(acc=OTHER), dict(acc="XX000010"), dict(acc=pending), dict(acc="XX000013"),
                     dict(acc="XX000014"), dict(acc="XX000015", status="excluded"),
                     dict(acc="XX000016", status="review"), dict(acc="XX000017", species=GENUS + "-homini8"),
                     dict(acc="XX000018", digest=sha(ACC.encode())),
                     dict(acc="XX000019", digest=sha(b"XX000010")))
    update_monitors(review, after, previous=before, baseline={OTHER})
    assert all(not item["attention"] for item in review["monitored"].values())
    assert not review["monitored"][ACC]["alternatives"]


def test_prioritize_cluster_then_representatives_keep_alert_until_review():
    review = setup_watch()
    before = snapshot(review)
    after = snapshot(review, dict(acc="XX000005", leader=ACC), dict(acc="XX000004"),
                     dict(acc="XX000003", leader="XX000004"), dict(acc="XX000002", digest=sha(b"XX000005")))
    saved, original = deepcopy(after), deepcopy(review["records"])
    update_monitors(review, after, previous=before)
    assert review["records"] == original and after == saved
    watch = review["monitored"][ACC]
    assert watch["attention"] and watch["alternatives"] == ["XX000005", "XX000004", "XX000003"]
    unchanged = deepcopy(review)
    update_monitors(review, after, previous=after)
    assert review == unchanged
    update_monitors(review, after, baseline=(ACC,), previous=before)
    assert not watch["attention"] and not watch["alternatives"]
    assert review == setup_watch()


def test_monitoring_is_bound_to_an_unchanged_record_and_expires_when_unavailable():
    for change in ("withdraw", "missing", "new_version", "held", "superseded", "new_species"):
        review = setup_watch()
        before = snapshot(review)
        if change == "withdraw":
            review["withdrawn"] = {ACC: {}}
        elif change == "superseded":
            review["records"][review["monitored"][ACC]["review_id"]]["status"] = "superseded"
        item = dict(acc=ACC)
        if change == "new_version":
            item["digest"] = sha(b"version 2")
        if change == "new_species":
            item["species"] = GENUS + "-homini200"
        if change == "held":
            item["status"] = "review"
        after = snapshot(review, *([] if change == "missing" else [item]), watched=False)
        update_monitors(review, after, previous=before)
        assert "monitored" not in review


def test_peer_update_and_removal_refresh_alternatives_without_automatic_exclusion():
    review = setup_watch()
    before = snapshot(review, dict(acc=OTHER))
    metadata = dict(before)
    metadata["all_sequences.fasta"] = before["all_sequences.fasta"].replace(b"HOST=NA", b"HOST=Updated")
    update_monitors(review, metadata, previous=before)
    assert review == setup_watch()
    changed = snapshot(review, dict(acc=OTHER, digest=sha(b"revised")))
    update_monitors(review, changed, previous=metadata)
    assert review["monitored"][ACC]["alternatives"] == [OTHER]
    update_monitors(review, snapshot(review), previous=changed)
    assert review == setup_watch()
    clear_monitor(review, ACC)
    clear_monitor(review, ACC)
    assert "monitored" not in review
    update_monitors(review, {})
    assert "monitored" not in review


@pytest.mark.parametrize("change", ["download", "pending", "wrong_digest", "withdrawn", "excluded", "other_genus"])
def test_reject_invalid_monitor_origin(change):
    review = empty_review(GENUS)
    key = validate(review, ACC)
    row = review["records"][key]
    if change == "download":
        row["kinds"] = ["download"]
    elif change == "pending":
        row["status"] = "open"
    elif change == "wrong_digest":
        row["sequence_sha256"] = sha(b"unrelated")
    elif change == "withdrawn":
        review["withdrawn"] = {ACC: {}}
    files = snapshot(review, dict(acc=ACC, status="excluded" if change == "excluded" else "eligible"), watched=False)
    with pytest.raises(ValueError):
        register_monitor(review, key, "Other-type" if change == "other_genus" else SPECIES, files)
    assert "monitored" not in review


def test_hold_or_pending_cluster_is_not_an_alternative_until_resolved():
    review = setup_watch()
    original = snapshot(review)
    review["records"]["pending"] = dict(status="open", accession=OTHER)
    provisional = snapshot(review, dict(acc=OTHER), dict(acc="XX000003", pending=ACC))
    update_monitors(review, provisional, previous=original)
    assert review["monitored"][ACC]["alternatives"] == []
    review["records"]["pending"]["status"] = "validated"
    resolved = snapshot(review, dict(acc=OTHER), dict(acc="XX000003"))
    update_monitors(review, resolved, previous=provisional)
    assert review["monitored"][ACC]["alternatives"] == [OTHER, "XX000003"]


def test_registering_another_watch_never_suggests_it_as_an_alternative():
    review = setup_watch()
    saved = snapshot(review)
    register_monitor(review, validate(review, OTHER), SPECIES, saved)
    added = snapshot(review, dict(acc=OTHER))
    update_monitors(review, added, baseline=(OTHER,), previous=saved)
    assert all(not item["attention"] for item in review["monitored"].values())
    clear_monitor(review, OTHER)
    final = snapshot(review, dict(acc=OTHER))
    update_monitors(review, final, previous=added)
    assert review["monitored"][ACC]["alternatives"] == [OTHER]


def omit_from_tree(snapshot, *accessions):
    headers = snapshot["all_sequences.fasta"].splitlines(keepends=True)
    snapshot["representatives.fasta"] = snapshot["all_sequences.fasta"]
    snapshot["all_sequences.fasta"] = b"".join(
        h for h in headers if h[1:].split(b",", 1)[0].decode() not in accessions)


def test_omitted_representative_keeps_monitor_when_eligible_but_cannot_be_an_alternative():
    review = setup_watch()
    before = snapshot(review)
    omit_from_tree(before, ACC)
    current = snapshot(review, dict(acc=OTHER), dict(acc="XX000003"))
    omit_from_tree(current, ACC, OTHER)
    update_monitors(review, current, previous=before)
    watch = deepcopy(review["monitored"][ACC])
    assert watch["attention"] and watch["alternatives"] == ["XX000003"]
    update_monitors(review, current, previous=current)
    assert review["monitored"][ACC] == watch


@pytest.mark.parametrize("changed", [
    dict(leader=OTHER), dict(status="excluded"), dict(status="review"),
    dict(species=GENUS + "-changed"), dict(digest=sha(b"revision")),
])
def test_omitted_watch_requires_the_same_eligible_representative(changed):
    review = setup_watch()
    current = snapshot(review, dict(acc=ACC, **changed), watched=False)
    omit_from_tree(current, ACC)
    update_monitors(review, current, previous=snapshot(review))
    assert "monitored" not in review
