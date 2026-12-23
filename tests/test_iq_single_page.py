"""Offline public stage delivery, in either order and with retries."""

import json
import subprocess

import pytest

from scanellome_db import publication, public_jobs
from scanellome_db.visualization import dual_inference as iq, publish, render_pages
from scanellome_db.visualization.single_page import publish_single
from test_public_iq_record import pair
from test_public_tree import GENUS, VERSION, partial
from test_publication_trees import pages, catalog, install, tree_record


@pytest.fixture
def delivery(repo, pair, pages, monkeypatch):
    def git(*args):
        subprocess.run(["git", "-c", "user.name=Local", "-c", "user.email=test@example.invalid",
                        *args], cwd=repo.root, check=True)

    monkeypatch.delenv("GITHUB_SHA", raising=False)
    monkeypatch.delenv("GITHUB_OUTPUT", raising=False)
    git("init", "-q")
    git("add", "src", "FASTA")
    git("commit", "-qm", "Fixture")
    git("tag", GENUS + "_" + VERSION)
    service = publication.Publisher(repo.root)
    item = public_jobs.release(service, "alpha")
    (pages / "index.html").write_text(catalog(install(pages, [tree_record(GENUS, VERSION)])))
    monkeypatch.setattr(publish, "render", render_pages.render)

    def apply(api, planner, msg):
        files = planner(pages)
        for key, data in files.items():
            path = pages / key
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
        return files

    monkeypatch.setattr(service, "commit_pages", apply)
    unit = public_jobs.prepare(pair.parent / "plan", item, repo.root)
    work = pair.parent / "plan" / unit["unit"]
    for name in (*iq.ALIGNMENTS.values(), "align.log"):
        (work / name).write_bytes((pair / name).read_bytes())
    alignment = iq._alignment_data(work, iq._alignment_policy(work / "input.fa", "public", 4, "MAFFT v7"))
    (work / "alignment.json").write_bytes(iq._encode(alignment))
    for key in ("nt", "aa"):
        stage = work / key
        stage.mkdir()
        nwk = (pair / iq.TREES[key]).read_bytes().strip()
        (stage / "tree.nwk").write_bytes(nwk)
        result = iq._result(alignment, key, 4, "IQ-TREE version 2.0.7", nwk)
        (stage / "result.json").write_bytes(iq._encode(result))
    return work, lambda key, **kw: publish_single(work, item, repo.root, service, None, key, **kw)


@pytest.mark.parametrize("first,second", [("nt", "aa"), ("aa", "nt")])
def test_independent_publication(delivery, first, second):
    work, send = delivery
    other = work.parent / "other"
    (work / second).rename(other)
    page = "phylogeny/alphatorquevirus.html"
    files = send(first)
    html = files[page].decode()
    record = publish.payload(html)["alphatorquevirus"]
    assert record["single_iq"]["result"]["molecule"] == first
    assert record["newick"] == (work / first / "tree.nwk").read_text()
    assert "iqtree" not in record and "aa_newick" not in record and 'id="iq-aa"' not in html
    assert second.upper() + " tree pending" in html
    assert 'aria-pressed="true">' + first.upper() in html
    assert "return changes[current];" in html
    assert "phylogeny/data/alphatorquevirus/changes-0.bin" in files
    assert not any(path.startswith("candidates/") for path in files)
    assert not send(first)
    other.rename(work / second)
    (work / first).rename(other)
    completed = send(second)[page].decode()
    assert 'id="iq-aa"' in completed and " tree pending" not in completed
    pair = publish.payload(completed)["alphatorquevirus"]
    assert "single_iq" not in pair and set(pair["iqtree"]["tree_sha256"]) == {"nt", "aa"}
    assert pair["aa_newick" if first == "aa" else "newick"] == record["newick"]
    assert not send(second)


@pytest.mark.parametrize("name", ["unit.json", "alignment.json", "nt/result.json", "nt/tree.nwk"])
def test_changed_artifacts_are_refused(delivery, name):
    work, send = delivery
    (work / name).write_text("{}" if name.endswith(".json") else "(M:2,N:4);")
    with pytest.raises((KeyError, ValueError)):
        send("nt")


def test_different_alignments_do_not_mix(delivery):
    work, send = delivery
    send("aa")
    manifest = work / "alignment.json"
    alignment = json.loads(manifest.read_bytes())
    alignment["mafft"] = "MAFFT v8"
    manifest.write_bytes(iq._encode(alignment))
    nwk = (work / "nt/tree.nwk").read_bytes()
    (work / "nt/result.json").write_bytes(iq._encode(iq._result(alignment, "nt", 4, "IQ-TREE version 2.0.7", nwk)))
    with pytest.raises(ValueError, match="different releases or alignments"):
        send("nt")


def test_release_changed_between_stages(delivery, pages):
    _, send = delivery
    send("nt")
    path = pages / "phylogeny" / "alphatorquevirus.html"
    original = path.read_bytes()
    index = pages / "index.html"
    index.write_text(index.read_text().replace(GENUS + "_" + VERSION, GENUS + "_2027.1"))
    with pytest.raises(ValueError, match="release changed"):
        send("aa")
    assert path.read_bytes() == original


def test_existing_manifest_corruption_blocks_pair(delivery, pages):
    _, send = delivery
    send("aa")
    path = pages / "phylogeny" / "alphatorquevirus.html"
    html = path.read_text()
    checksum = publish.payload(html)["alphatorquevirus"]["single_iq"]["result"]["tree_sha256"]
    html = html.replace(checksum, "0" * 64)
    path.write_text(html)
    with pytest.raises(ValueError, match="Inconsistent single"):
        send("nt")
    assert path.read_text() == html


def test_complete_pair_stays_available_until_both_replacement_results_arrive(delivery, pages):
    _, send = delivery
    page = "phylogeny/alphatorquevirus.html"
    send("nt", batch=10)
    send("aa", batch=10)
    before = (pages / page).read_bytes()
    assert not send("nt", batch=10)
    assert not send("aa", batch=10)
    assert page not in send("aa", batch=20)
    assert (pages / page).read_bytes() == before
    assert not send("aa", batch=20)
    assert not send("nt", batch=15)
    assert page in send("nt", batch=20)
    assert not send("nt", batch=20)
    assert not send("aa", batch=20)
    assert 'id="iq-aa"' in (pages / page).read_text()


def test_newer_alignment_is_never_combined_with_an_older_run(delivery):
    _, send = delivery
    page = "phylogeny/alphatorquevirus.html"
    send("nt", batch=10)
    assert "NT tree pending" in send("aa", batch=20)[page].decode()
    assert not send("nt", batch=10)
    assert "tree pending" not in send("nt", batch=20)[page].decode()
