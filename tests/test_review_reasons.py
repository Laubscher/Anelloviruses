import csv
from copy import deepcopy
import io

import pytest

from scanellome_db.candidate_state import empty_review, json_bytes, observe_review, review_table, sha
from scanellome_db.registry import Entry, reason_code
from scanellome_db.review_reasons import eligible_rechecks, normalize_review, previous_reasons, replace_reasons


GENUS = "Betatorquevirus"
ACC = "XY123456"
MISSING = "missing_ictv_status"
QC = "candidate_qc:long_n_terminus"


def observe(review, files, reason, origin="old", kind="orf1", sequence=None):
    return observe_review(review, files, accession=ACC, sequence=sequence or ("AAA" if kind == "orf1" else "CCC"),
                          reasons=[reason], origin=origin, kind=kind, header=ACC)


def sample(reason=MISSING, *, status="deferred", paired=True, merged=False):
    review, files = empty_review(GENUS), {}
    key = observe(review, files, reason)
    if paired:
        observe(review, files, reason, kind="download", sequence="AAA" if merged else "CCC")
    for row in review["records"].values():
        row["registry_status_at_hold"] = status
    return key, review, files


def bundle(review, files, members=None, tree=None):
    contents = dict(files)
    contents.update({"review.json": json_bytes(review), "members.json": json_bytes(members or {}),
                     "tree_snapshot.json": json_bytes(tree or {"representatives": []}),
                     "representatives.fasta": b"", "all_sequences.fasta": b""})
    hashes = {name.split(".")[0] + "_sha256": sha(raw) for name, raw in contents.items() if "/" not in name}
    return dict(files=contents, state=dict(hashes, genus=GENUS))


def registry(reason=QC, status="review"):
    return {ACC: Entry(status, reason_code(reason), False, False, "apply")}


@pytest.mark.parametrize("current", [QC, "possible_internal_stop"])
def test_normalization_preserves_original_evidence_and_checks_both_rows(current):
    key, review, files = sample()
    original = deepcopy(review)
    for kind in ("download", "orf1"):
        observe(review, files, current, "new", kind)
    assert normalize_review(review, registry(current)) == 2
    for uid, row in review["records"].items():
        assert row["reasons"] == [current] and row["registry_status_at_hold"] == "review"
        assert previous_reasons(row) == [MISSING]
        old, = row["prior_holds"]
        assert old["registry_status_at_hold"] == "deferred" and old["reasons"] == [MISSING]
        assert set(old["origins"]) == {"old", "new"}
        assert old["headers"] == original["records"][uid]["headers"]
        assert old["kinds"] == original["records"][uid]["kinds"]
    saved = deepcopy(review)
    assert normalize_review(review, registry(current)) == 0
    observe(review, files, MISSING)
    assert review == saved
    assert not eligible_rechecks(GENUS, bundle(review, files))
    rows = list(csv.DictReader(io.StringIO(review_table(review).decode()), delimiter="\t"))
    assert len(rows) == 2 and all(r["previous_reasons"] == MISSING and r["reasons"] == current for r in rows)


@pytest.mark.parametrize("conflict", ["one_origin", "registry", "sibling", "withdrawn", "competing",
                                      "compound", "closed", "ambiguous", "not_deferred", "other"])
def test_unverified_retries_do_not_hide_active_flags(conflict):
    key, review, files = sample()
    entries = registry()
    row = review["records"][key]
    for kind in ("download", "orf1"):
        observe(review, files, QC, "old" if conflict == "one_origin" else "new", kind)
    if conflict == "registry":
        entries = registry(QC + "+missing_ictv_status")
    elif conflict == "sibling":
        row["reasons"] = [QC]
    elif conflict == "withdrawn":
        review["withdrawn"] = {ACC: {}}
    elif conflict == "competing":
        observe(review, files, QC, sequence="GGG")
    elif conflict == "closed":
        for item in review["records"].values():
            item["status"] = "validated"
    elif conflict == "not_deferred":
        for item in review["records"].values():
            item["registry_status_at_hold"] = "review"
    elif conflict in {"compound", "ambiguous", "other"}:
        extra = {"compound": MISSING + "+no_hit", "ambiguous": "candidate_qc:invalid_orf",
                 "other": "multiple_species"}[conflict]
        for item in review["records"].values():
            item["reasons"].append(extra)
    before = deepcopy(review)
    assert normalize_review(review, entries) == 0
    assert review == before


def test_explicit_recheck_retains_origins_and_distinguishes_simultaneous_flags():
    key, review, files = sample(paired=False)
    row = review["records"][key]
    assert "previous_reasons" not in review_table(review).decode()
    replace_reasons(row, [QC, QC], "review", "new")
    replace_reasons(row, QC, "review", "new")
    assert len(row["prior_holds"]) == 1 and previous_reasons(row) == [MISSING]
    assert row["reasons"] == [QC] and row["origins"] == ["new", "old"]
    assert row["headers"] == [ACC] and row["kinds"] == ["orf1"]
    observe(review, files, MISSING, "new")
    assert set(row["reasons"]) == {QC, MISSING} and previous_reasons(row) == []
    replace_reasons(row, [], "integrated", "last")
    assert set(previous_reasons(row)) == {MISSING, QC}
    assert row["origins"] == ["last", "new", "old"]


@pytest.mark.parametrize("reason", [
    MISSING, "reference_review=KF123456", "group_reference_review=AB1234,XY1234",
    "ictv_conflict", "invalid_ictv_status", "missing_or_conflicting_species_metadata", "host_unverified",
    "host_code_unverified", "recheck_assignment_changed", "recheck_unresolved",
    MISSING + "+group_reference_review=XY123456,ZZ123456",
])
def test_only_safe_metadata_reasons_are_recheckable(reason):
    for paired, merged in ((True, False), (True, True), (False, False)):
        key, review, files = sample(reason, paired=paired, merged=merged)
        assert eligible_rechecks(GENUS, bundle(review, files)) == {key: ACC}


@pytest.mark.parametrize("reason", [QC, "no_hit", "multiple_species", "other_genus", "reference_review=",
                                    "reference_review=XY1+possible_internal_stop", MISSING + "+", ""])
def test_other_or_mixed_reasons_are_not_rechecked(reason):
    _, review, files = sample(reason)
    assert not eligible_rechecks(GENUS, bundle(review, files))


def test_rechecking_ready_records_requires_a_verified_target():
    key, review, files = sample("ready_for_validation", status="review")
    assert not eligible_rechecks(GENUS, bundle(review, files))
    review["records"][key]["recheck"] = {"species": "Example"}
    assert eligible_rechecks(GENUS, bundle(review, files)) == {key: ACC}
    other, = [row for uid, row in review["records"].items() if uid != key]
    other["recheck"] = {"species": "Different"}
    assert not eligible_rechecks(GENUS, bundle(review, files))


@pytest.mark.parametrize("tamper", ["review.json", "members.json", "tree_snapshot.json",
                                    "all_sequences.fasta", "representatives.fasta", "download", "orf1"])
def test_recheck_rejects_corrupt_evidence(tamper):
    _, review, files = sample()
    snapshot = bundle(review, files)
    if tamper in {"download", "orf1"}:
        tamper, = [row["sequence_file"] for row in review["records"].values() if tamper in row["kinds"]]
    snapshot["files"][tamper] += b" "
    assert not eligible_rechecks(GENUS, snapshot)


def test_recheck_rejects_active_changes_or_competing_records():
    key, review, files = sample()
    for where in ("withdrawn", "start_revisions"):
        assert not eligible_rechecks(GENUS, bundle(dict(review, **{where: {ACC: {}}}), files))
    assert not eligible_rechecks(GENUS, bundle(review, files, members={ACC: {"status": "review"}}))
    tree = {"representatives": [], "omitted_records": [{"accession": ACC}]}
    assert not eligible_rechecks(GENUS, bundle(review, files, tree=tree))
    for patch in ({"recombination": {}}, {"status": "validated"}, {"registry_status_at_hold": "review"}):
        changed = deepcopy(review)
        changed["records"][key].update(patch)
        assert not eligible_rechecks(GENUS, bundle(changed, files))
    observe(review, files, MISSING, sequence="GGG")
    assert not eligible_rechecks(GENUS, bundle(review, files))


def test_registry_only_reaches_a_current_review(tmp_path, monkeypatch):
    from scanellome_db import candidate_pages, github_auth

    raw = json_bytes(dict(generation=1))
    (tmp_path / "state.json").write_bytes(raw)
    (tmp_path / "review.json").write_bytes(json_bytes(empty_review(GENUS)))
    (tmp_path / "review.html").write_bytes(b"old")
    captured = []

    def render(genus, current, *_):
        captured.append(current)
        return "new"

    monkeypatch.setattr(candidate_pages, "render_review", render)
    entries = registry()
    for state in (raw, b"outdated"):
        github_auth._refresh_review(tmp_path, GENUS, {"state_sha256": sha(raw)}, state, review_registry=entries)
    assert captured[0]["review_registry"] == entries
    assert "review_registry" not in captured[0]["files"] and "review_registry" not in captured[1]


@pytest.mark.parametrize("present", [True, False])
def test_publication_uses_the_registry_at_the_producer_commit(tmp_path, monkeypatch, present):
    from scanellome_db import candidate_pages
    from scanellome_db.registry import encode

    commit = "a" * 40

    class Service:
        def blob(self, ref, name):
            assert ref == commit
            return encode(registry()) if present and name == "src/accessions.tsv" else None

        def git(self, *args):
            return None

        def commit_pages(self, api, planner, message, before_push):
            return planner(tmp_path)

    def state(*_):
        return dict(state={"base_commit": commit}, state_sha256="b"*64, files={})

    monkeypatch.setattr(candidate_pages, "Publisher", lambda repo: Service())
    monkeypatch.setattr(candidate_pages, "_state_at", state)
    monkeypatch.setattr(candidate_pages, "plan", lambda page, states, trees, **kwargs: states[GENUS])
    current = candidate_pages.publish_candidates(tmp_path, tmp_path, commit, object(), genera=[GENUS], dry_run=False)
    assert current.get("review_registry") == (registry() if present else None)
    assert not current["files"]
