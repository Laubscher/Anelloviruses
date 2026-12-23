"""UI-only publication can retire old raw files on a genus with no tree job."""

import json

import pytest

from scanellome_db.candidate_state import empty_review, json_bytes, observe_review, review_table, sha
from scanellome_db.github_auth import refresh_pages
from scanellome_db.review_privacy import minimize, obsolete_downloads
from test_candidate_pages import GENUS, apply_plan, make_plan, pages, payload, snapshot_bundle, snapshot_tree


def publish_old(pages):
    bundle = snapshot_bundle()
    state, files = bundle["state"], bundle["files"]
    review = empty_review(GENUS)
    for kind, sequence in [("download", "CAAATGCCCTAACAA"), ("orf1", "ATGCCCTAA")]:
        key = observe_review(review, files, accession="XX123456", sequence=sequence, kind=kind,
                             reasons=["no_hit"], origin="test", header="XX123456.1")
        if kind == "download":
            raw = review["records"][key]["sequence_file"]
    state["counts"]["open_review"] = 2
    files["review.json"], files["review.tsv"] = json_bytes(review), review_table(review)
    state.update(review_sha256=sha(files["review.json"]), review_tsv_sha256=sha(files["review.tsv"]))
    files["state.json"] = json_bytes(state)
    bundle["state_sha256"] = sha(files["state.json"])
    old = make_plan(pages, bundle, {"groups": {"A": snapshot_tree(bundle, "A")}})
    apply_plan(pages, old)
    minimize(review, files)
    new = dict(state, parent_state_sha256=bundle["state_sha256"], generation=state["generation"] + 1,
               base_commit="1"*40, review_sha256=sha(json_bytes(review)), review_tsv_sha256=sha(review_table(review)))
    return old, new, "candidates/alphatorquevirus/" + raw


@pytest.mark.parametrize("stale", [False, True])
def test_site_refresh_sanitizes_without_replacing_tree_or_authorizing_older_editors(pages, stale):
    before, new, raw = publish_old(pages)
    if stale:
        new["all_sequences_sha256"] = "d" * 64
    current = {GENUS: json_bytes(new)}
    changes = refresh_pages(pages, current_states=current)
    prefix = "candidates/alphatorquevirus/"
    assert obsolete_downloads(pages, changes) == {raw}
    assert raw.split("/")[-1].encode() not in changes[prefix + "review.html"]
    assert b"Extracted ORF1" in changes[prefix + "review.html"]
    mark = changes[prefix + "state.json"]
    assert (mark == current[GENUS]) is (not stale)
    assert sha(changes[prefix + "review.json"]) == json.loads(mark)["review_sha256"]
    assert sha(changes[prefix + "review.tsv"]) == json.loads(mark)["review_tsv_sha256"]
    catalog = json.loads(changes["candidates/catalog.json"])["genera"][GENUS]
    assert catalog["state_sha256"] == sha(mark)
    tree = "candidates/alphatorquevirus-a.html"
    old = payload(before[tree])["sets"][GENUS.lower()]
    now = payload(changes[tree])["sets"][GENUS.lower()]
    assert now["newick"] == old["newick"] and now["candidate_snapshot"] == old["candidate_snapshot"]
    assert now["candidate_publication"]["state_sha256"] == sha(mark)
    if stale:
        assert "curation_context" not in now and "annotation_context" not in now
    else:
        assert now["curation_context"]["state_sha256"] == sha(mark)
    apply_plan(pages, changes)
    (pages / raw).unlink()
    rerun = refresh_pages(pages, current_states=current)
    assert prefix + "review.json" not in rerun and not obsolete_downloads(pages, rerun)


def test_unverified_source_prevents_site_cleanup(pages):
    _, new, raw = publish_old(pages)
    (pages / raw).write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="Unverified"):
        refresh_pages(pages, current_states={GENUS: json_bytes(new)})


def test_replaced_ledger_removes_superseded_download_but_leaves_the_orf1(pages):
    _, _, raw = publish_old(pages)
    next_page = {"candidates/alphatorquevirus/review.json": json_bytes(empty_review(GENUS))}
    assert obsolete_downloads(pages, next_page) == {raw}


def test_publish_after_metadata_only_projection_keeps_git_parent_check(pages, tmp_path):
    import subprocess
    from scanellome_db.candidate_pages import plan, state_files
    from scanellome_db.publication import Publisher

    old, fresh, raw = publish_old(pages)
    prefix = "candidates/alphatorquevirus/"
    repo = tmp_path / "dev"
    repo.mkdir()
    apply_plan(repo, {k.replace(prefix, "candidates/" + GENUS + "/"): v for k, v in old.items()
                      if k.startswith(prefix)})
    subprocess.run(["git", "init", "-q"], cwd=repo, check=True)
    service = Publisher(repo)
    service.git("add", "candidates")
    service.git("-c", "user.name=test", "-c", "user.email=test@example.org", "commit", "-qm", "fixture")
    commit = service.git("rev-parse", "HEAD").decode().strip()
    cat = pages / "candidates/catalog.json"
    catalog = json.loads(cat.read_bytes())
    catalog["genera"][GENUS]["producer_commit"] = commit
    cat.write_bytes(json_bytes(catalog))

    fresh["samples_sha256"] = sha(b"{}\n")
    changes = refresh_pages(pages, current_states={GENUS: json_bytes(fresh)})
    apply_plan(pages, changes)
    (pages / raw).unlink()
    state = dict(fresh)
    files = {k[len(prefix):]: data for k, data in old.items() if k.startswith(prefix) and k != raw and (k[len(prefix):] in state_files(state) or "/sequences/" in k)}
    for name in ("review.json", "review.tsv"):
        files[name] = changes[prefix + name]
    files["samples.json"] = b"{}\n"
    def publish(*, trusted=True):
        files["state.json"] = json_bytes(state)
        bundle = dict(state=state, files=files, state_sha256=sha(files["state.json"]))
        return plan(pages, {GENUS: bundle}, {}, latest_states={GENUS: bundle},
                    producer_commit=commit, service=service if trusted else None)

    with pytest.raises(ValueError, match="parent state"):
        publish(trusted=False)
    new = publish()
    assert new[prefix + "state.json"] == json_bytes(fresh)
    assert raw not in new and not (pages / raw).exists()
    state["parent_state_sha256"] = "1" * 64
    with pytest.raises(ValueError, match="parent state"):
        publish()
    state.update(fresh)
    for name in ("state.json", "review.json", "review.tsv"):
        path = pages / prefix / name
        data = path.read_bytes()
        path.write_bytes(data + b" ")
        with pytest.raises(ValueError, match="parent state"):
            publish()
        path.write_bytes(data)
