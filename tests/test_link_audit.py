"""Read-only linkage review against the candidate's measured identity archive."""

from copy import deepcopy
import json

import pytest

from scanellome_db import align, identity_store
from scanellome_db.candidate_annotations import empty_annotations
from scanellome_db.candidate_state import json_bytes, sha
from scanellome_db.link_audit import audit


GENUS = "Alphatorquevirus"
A, B, C, D, E, F = (f"XY23456{i}" for i in range(6))


def snapshot(repo, *, archive=True):
    members = {
        key: dict(status="eligible", representative=rep, sequence_sha256=sha(key.encode()))
        for key, rep in ((A, B), (B, B), (C, B), (D, B), (E, E), (F, B))
    }
    members[C]["link_review"] = True
    members[F]["status"] = "excluded"
    ledger = empty_annotations(GENUS)
    ledger["inherited"] = {
        A: dict(representative=B, sequence_sha256=members[A]["sequence_sha256"], value="C1"),
        D: dict(representative=E, sequence_sha256=members[D]["sequence_sha256"], value="C2"),
    }
    files = {"members.json": json_bytes(members), "annotations.json": json_bytes(ledger)}
    state = dict(genus=GENUS, target_version="2026.2", members_sha256=sha(files["members.json"]),
                 annotations_sha256=sha(files["annotations.json"]))
    if archive:
        path = repo.root / "identities"
        path.mkdir()
        table = {key: (row["sequence_sha256"], 300, "1", GENUS + "_homin1",
                       "representative" if key == row["representative"] else "member", "verified")
                 for key, row in members.items()}
        # An archived comparison against E must not substitute for a missing pair against B.
        pairs = [(A, B, 269, 300), (A, E, 300, 300), (B, C, 270, 300), (D, E, 280, 300)]
        identity_store._write_index(path / GENUS, GENUS, json_bytes(state), table, iter(pairs))
    return dict(state=state, files=files)


def test_exact_assigned_pairs_both_orders_and_separate_review_flags(repo):
    bundle = snapshot(repo)
    original = deepcopy(bundle)
    links = audit(repo, GENUS, bundle)
    assert set(links) == {A, C, D}
    assert links[A] == dict(representative=B, identity_pct=100 * 269 / 300, status="below_90",
                            inherited="C1", incomplete_panel=False)
    assert links[C] == dict(representative=B, identity_pct=90, status="ok",
                            inherited="", incomplete_panel=True)
    assert links[D] == dict(representative=B, identity_pct=None, status="unmeasured",
                            inherited="", incomplete_panel=False)
    assert bundle == original
    assert not (repo.root / "work").exists()


@pytest.mark.parametrize("changed", [A, B])
def test_reuse_only_if_both_digests_match(repo, changed):
    bundle = snapshot(repo)
    members = json.loads(bundle["files"]["members.json"])
    members[changed]["sequence_sha256"] = "f" * 64
    bundle["files"]["members.json"] = raw = json_bytes(members)
    bundle["state"]["members_sha256"] = sha(raw)
    links = audit(repo, GENUS, bundle)
    assert links[A]["status"] == "unmeasured" and links[A]["identity_pct"] is None
    assert links[C]["status"] == ("ok" if changed == A else "unmeasured")
    if changed == A:
        assert links[A]["inherited"] == ""


@pytest.mark.parametrize("archive", [False, True])
def test_no_calculation_for_missing_or_incompatible_index(repo, monkeypatch, archive):
    bundle = snapshot(repo, archive=archive)
    monkeypatch.setitem(align.METHOD, "revision", "changed")
    links = audit(repo, GENUS, bundle)
    assert all(row["status"] == "unmeasured" and row["identity_pct"] is None for row in links.values())
    assert links[A]["inherited"] == "C1"
    assert (repo.root / "identities").exists() is archive


def test_reject_modified_snapshot_or_archive(repo):
    bundle = snapshot(repo)
    page = repo.root / "identities" / GENUS / "pairs-00000.tsv"
    page.write_bytes(page.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="checksum"):
        audit(repo, GENUS, bundle)
    bundle["files"]["members.json"] += b" "
    with pytest.raises(ValueError, match="input mismatch"):
        audit(repo, GENUS, bundle)
