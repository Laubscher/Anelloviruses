from copy import deepcopy
import json
from types import SimpleNamespace

import pytest

from scanellome_db import candidate_pages, candidate_state, group_check, tree_ignores
from scanellome_db.visualization import candidate
from test_candidate_pages import COMMIT, GENUS, make_plan, pages, payload
from test_group_check import mock_results
from test_multiple_species_tree import ACC as MULTIPLE, NO_HIT, sample


PATH = f".github/requests/review-ignored/{GENUS}/2026.1.json"


def saved(*accessions, version="2026.1"):
    return json.dumps(dict(schema="scanellome-ignored-reviews-v1", genus=GENUS,
                           target_version=version, ignored=accessions)).encode()


@pytest.mark.parametrize("hidden,visible", [(NO_HIT, MULTIPLE), (MULTIPLE, NO_HIT)])
def test_ignore_before_inference_and_render_then_restore(tmp_path, monkeypatch, pages, hidden, visible):
    bundle, supplied, _ = sample()
    original = deepcopy(bundle)
    records, desc = candidate_pages.tree_inputs(GENUS, bundle)
    base = {k: v[0] for k, v in records.items()}
    labels = {k: dict(group="A", species="toy") for k in records}
    report = dict(ready=True, groups=desc["groups"], scope="candidate_sequences",
                  provenance=dict(candidate_tree=desc))
    monkeypatch.setattr(candidate_state, "load_candidate", lambda *a: bundle)
    monkeypatch.setattr(candidate, "_inspect", lambda *a, **kw: (
        report, (group_check.canonical_fasta(base), labels, {}, {})))
    path = tmp_path / PATH
    path.parent.mkdir(parents=True)
    path.with_name("2026.2.json").write_bytes(saved(visible, version="2026.2"))
    path.write_bytes(saved(hidden, "XY100001"))
    fasta, _, extras = group_check.whole_inputs(tmp_path, tmp_path, GENUS)
    assert set(extras) == {visible}
    assert fasta == group_check.canonical_fasta(base | extras)
    (tmp_path / "input.fa").write_bytes(fasta)
    nt = supplied["group_review"]["newick"].replace(")0.98:", ")85/95:").replace(
        "XY100002:0.2", f"(XY100002:0.1,{visible}:0.2)88/92:0.1")
    mock_results(tmp_path, nt, nt.replace("88/92", "82/94"))
    supplied["group_review"] = group_check.pair_from_work(tmp_path, GENUS, fasta, labels, extras)

    service = SimpleNamespace(blob=lambda ref, name: (tmp_path / name).read_bytes())
    pinned = tree_ignores.committed_ignores(service, COMMIT, GENUS, bundle)
    assert pinned == {hidden}
    path.unlink()
    result = make_plan(pages, dict(bundle, tree_ignored=pinned), supplied)
    whole = payload(result["candidates/alphatorquevirus-whole.html"])["sets"][GENUS.lower()]
    for tree in ("newick", "aa_newick"):
        assert hidden not in whole[tree] and visible in whole[tree] and "XY100001" in whole[tree]
    review = result["candidates/alphatorquevirus/review.html"]
    for acc, reason in [(NO_HIT, "no_hit"), (MULTIPLE, "multiple_species")]:
        assert acc.encode() in review
        assert (f"?{reason}={acc}".encode() in review) == (acc == visible)
    assert bundle == original
    assert set(group_check.whole_inputs(tmp_path, tmp_path, GENUS)[2]) == {NO_HIT, MULTIPLE}
    with pytest.raises(ValueError, match="Incompatible IQ-TREE pair"):
        make_plan(pages, dict(bundle, tree_ignored=frozenset()), supplied)


@pytest.mark.parametrize("before,after,expected", [
    (None, saved(NO_HIT), ["alpha"]),
    (saved(MULTIPLE), None, ["alpha"]),
    (saved(MULTIPLE), saved(MULTIPLE, "XY100001", "ZZ000000"), []),
])
def test_rebuild_only_for_changed_pending_tips(tmp_path, monkeypatch, before, after, expected):
    bundle, _, _ = sample()
    refs = {COMMIT: before, "HEAD": after}
    service = SimpleNamespace(git=lambda *a: (PATH + "\0").encode(),
                              blob=lambda ref, name: refs[ref])
    monkeypatch.setattr(tree_ignores, "Publisher", lambda repo: service)
    monkeypatch.setattr(tree_ignores, "load_candidate", lambda *a: bundle)
    assert tree_ignores.changed_genera(tmp_path, COMMIT) == expected


def test_ignore_change_invalidates_publication_even_with_unchanged_state(tmp_path, monkeypatch):
    bundle, _, _ = sample()
    monkeypatch.setattr(candidate_pages, "Publisher", lambda repo: SimpleNamespace(git=lambda *a: None))
    monkeypatch.setattr(candidate_pages, "_state_at", lambda service, ref, genus: dict(
        bundle, tree_ignored=frozenset() if ref == COMMIT else frozenset({NO_HIT})))
    with pytest.raises(ValueError, match="Ignored review tips changed"):
        candidate_pages.publish_candidates(tmp_path, tmp_path, COMMIT, genera=[GENUS])
