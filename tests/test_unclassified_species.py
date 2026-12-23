"""Species evidence must remain separate from saved taxonomy and retry ownership."""

from types import SimpleNamespace

import pytest

from scanellome_db import registry, unclassified_species as evidence
from scanellome_db.candidate_state import json_bytes, sha
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.unclassified import PREFIX
from scanellome_db.unclassified_curation import GUIDES, automatic_fasta
from test_unclassified_candidates import ACC, SEQ, pending
from test_unclassified_curation import apply, inventory, request
from test_review_projection_retention import retry

HE = GENERA["he"]
ONE, TWO = (HE + "_homin" + str(i) for i in (1, 2))


class Cache:
    def __init__(self, values):
        self.values = values

    def lookup(self, a, b, ha, hb):
        assert a == ACC and ha == "query" and hb == b
        return self.values.get(b)


@pytest.mark.parametrize("pairs,status", [
    ([(68, 100), (68, 100), (68, 100)], "no_hit"),
    ([(69, 100), (68, 100), (69, 100)], "exactly_69"),
    ([(71, 100), (70, 100), (69, 100)], "single_species"),
    ([(71, 100), (71, 100), (6901, 10001)], "multiple_species"),
])
def test_full_genus_evidence_counts_species_not_references(pairs, status):
    row = dict(accession=ACC, sequence_sha256="query")
    refs = {"B": (ONE, "B", ""), "A": (ONE, "A", ""), "C": (TWO, "C", "")}
    report = evidence._assess(row, refs, {}, Cache(dict(zip(refs, pairs))), None)
    assert report["status"] == status
    assert report["compared"] == report["total"] == 3
    if status == "multiple_species":
        assert [h["above"] for h in report["hits"]] == [2, 1]
        assert report["hits"][0]["reference"] == "A"
        assert report["hits"][1]["identity"] > 69


def test_incomplete_panel_cannot_conclude_no_hit():
    def invalid(*args):
        raise ValueError("not usable")
    row = dict(accession=ACC, sequence_sha256="query", nt=SEQ)
    refs = {"A": (ONE, "A", "test"), "B": (TWO, "B", "")}
    report = evidence._assess(row, refs, {}, Cache({"B": (50, 100)}),
                              SimpleNamespace(pool=None, compare=invalid))
    assert (report["compared"], report["total"], report["status"]) == (1, 2, "incomplete")


def panel(repo, name=ONE):
    folder = repo.root / "candidates" / HE
    folder.mkdir(exist_ok=True)
    members = json_bytes({"REF1": dict(status="eligible", sequence_sha256=sha(SEQ.encode()))})
    raw = (f">REF1,GENUS={HE},GROUP=n/a,SPECIES={name},GENOTYPE=n/a,HOST=n/a,ICTV=True\n{SEQ}\n").encode()
    (folder / "members.json").write_bytes(members)
    (folder / "all_sequences.fasta").write_bytes(raw)
    (folder / "state.json").write_bytes(json_bytes(dict(genus=HE, members_sha256=sha(members),
                                                      all_sequences_sha256=sha(raw))))
    entries = registry.parse(repo.history.read_bytes())
    entries["REF1"] = registry.Entry("integrated", "record_present", True, True, "apply")
    repo.history.write_bytes(registry.encode(entries))


def test_selected_genus_reassesses_once_and_rejects_old_evidence(pending, monkeypatch):
    repo = pending
    panel(repo)
    root = repo.root
    hint = dict(genus=HE, candidate=HE, method="clade", version=ACC + ".1", sequence_sha256=sha(SEQ.encode()),
                nt={"anchors": ["REF1"]}, identities=[dict(reference="REF1", identity=1)])
    (root / GUIDES).write_bytes(json_bytes({ACC: hint}))
    monkeypatch.setattr("scanellome_db.screening.genus_guide.panel", lambda *_: {"REF1": (HE, "", SEQ)})
    ledger = root / PREFIX / "review.json"
    before = ledger.read_bytes()
    history = repo.history.read_bytes()
    projection = automatic_fasta(root, HE)
    assert evidence.refresh(root, [GENERA["beta"]]) == {}
    assert ledger.read_bytes() == before
    assert evidence.refresh(root, [HE]) == {ACC: "single_species"}
    reviewed = ledger.read_bytes()
    assert reviewed != before
    row = inventory(root)[0][ACC]
    assert row["species_review"]["hits"][0]["species"] == ONE
    assert row["identities"][0]["identity"] == 100
    assert row["current"]["species"] == ""
    assert repo.history.read_bytes() == history and automatic_fasta(root, HE) == projection
    with monkeypatch.context() as m:
        m.setattr(evidence, "_assess", lambda *args: pytest.fail("recomputed an unchanged review"))
        assert evidence.refresh(root, [UNCLASSIFIED]) == {ACC: "single_species"}
        assert ledger.read_bytes() == reviewed
    panel(repo, TWO)
    stale = inventory(root)[0][ACC]
    assert "species_review" not in stale and stale["genus_hint"]["species_refresh_pending"]
    assert stale["token"] != row["token"]
    evidence.refresh(root, [HE])
    assert inventory(root)[0][ACC]["species_review"]["hits"][0]["species"] == TWO
    monkeypatch.setitem(evidence.METHOD, "revision", "changed")
    assert "species_review" not in inventory(root)[0][ACC]
    evidence.refresh(root, [HE])
    assert inventory(root)[0][ACC]["species_review"]["method"] == "changed"
    apply(root, request(root, keys=[ACC], genus=HE, species=TWO))
    assert evidence.refresh(root, [HE]) == {}
    assert inventory(root)[0][ACC]["current"]["species"] == TWO


@pytest.mark.parametrize("status", ["incomplete", "no_signal"])
def test_multiple_review_keeps_screen_guard_and_registry_reason(pending, status):
    retry(pending, "multiple_species", status)
    panel(pending)
    edit = request(pending.root, keys=[ACC], genus=HE, species=ONE)
    if status == "incomplete":
        with pytest.raises(ValueError, match="3SEQ"):
            apply(pending.root, edit)
        apply(pending.root, request(pending.root, keys=[ACC], genus=HE))
    else:
        apply(pending.root, edit)
    entry = registry.parse(pending.history.read_bytes())[ACC]
    assert entry.reason == "multiple_species" and entry.source == "unclassified_curation"


def test_saved_scores_cannot_override_a_changed_genus_guide(pending):
    import json

    root = pending.root
    panel(pending)
    hint = dict(genus=HE, candidate=HE, method="clade", version=ACC + ".1", sequence_sha256=sha(SEQ.encode()))
    (root / GUIDES).write_bytes(json_bytes({ACC: hint}))
    assert evidence.refresh(root, [HE]) == {ACC: "single_species"}
    ledger = json.loads((root / PREFIX / "review.json").read_bytes())
    assert all("genus_hint" not in row for row in ledger["records"].values())
    assert inventory(root)[0][ACC]["species_review"]["genus"] == HE
    (root / GUIDES).write_bytes(json_bytes({ACC: dict(hint, genus="", candidate="", method="conflict")}))
    row = inventory(root)[0][ACC]
    assert "species_review" not in row and row["genus_hint"]["method"] == "conflict"
    assert not automatic_fasta(root, HE)
