import json

import pytest

from scanellome_db.candidate_cycle import _tree_snapshot
from scanellome_db.candidate_state import empty_review, json_bytes, sha
from scanellome_db.core import accession, read_fasta
from scanellome_db.review_edit import eligible_corrections
from scanellome_db.review_removal import eligible_removals
from scanellome_db.visualization.protein import ORF1Error


GENUS = "Alphatorquevirus"
HELD = "XY123451"


@pytest.fixture
def tree_review(repo, monkeypatch):
    published = repo.fasta / f"{GENUS}_2025.3.fasta"
    (header, sequence), = read_fasta(published)
    leader = accession(header)
    final = {leader: (header, sequence)}
    current = {**final, HELD: (header.replace(leader, HELD), sequence)}
    members = {key: dict(status="eligible", representative=leader, sequence_sha256=sha(sequence.encode()))
               for key in current}
    review, sequences = empty_review(GENUS), {}

    def preview(_, key):
        if key == HELD:
            raise ORF1Error("orf1_frame", "Test omission")

    monkeypatch.setattr("scanellome_db.candidate_cycle.translate_preview", preview)

    def refresh(previous=None):
        tree, count = _tree_snapshot(current, final, members, published, review, sequences, previous)
        assert count == 1
        files = dict(tree, **sequences)
        files.update({"members.json": json_bytes(members), "review.json": json_bytes(review),
                      "representatives.fasta": published.read_bytes()})
        state = {name.split(".")[0] + "_sha256": sha(data) for name, data in files.items()}
        return dict(files=files, state=dict(state, genus=GENUS))

    before = refresh()
    return before, refresh, review, members, current


def test_tree_review_actions_survive_refresh(tree_review):
    before, refresh, review, _, _ = tree_review
    key, = review["records"]
    for bundle in (before, refresh(before)):
        assert eligible_removals(GENUS, bundle) == {key: HELD}
        assert eligible_corrections(GENUS, bundle) == {key: HELD}
        assert bundle["files"] == before["files"]


@pytest.mark.parametrize("change", ["closed", "reason", "sequence", "excluded"])
def test_stale_tree_omissions_are_dropped(tree_review, change):
    before, refresh, review, members, current = tree_review
    row, = review["records"].values()
    if change == "closed":
        row["status"] = "superseded"
    elif change == "reason":
        row["reasons"] = ["candidate_tree:orf1_boundaries"]
    elif change == "sequence":
        header, sequence = current[HELD]
        current[HELD] = (header, sequence[:-1])
        members[HELD]["sequence_sha256"] = sha(sequence[:-1].encode())
    else:
        members[HELD]["status"] = "excluded"
    after = refresh(before)
    assert json.loads(after["files"]["tree_snapshot.json"])["omitted_records"] == []
    assert not eligible_removals(GENUS, after)
