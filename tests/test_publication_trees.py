"""Publication boundaries for existing and first grouped-genus trees."""

import base64
import copy
import gzip
import json

import pytest

from scanellome_db.config import GENERA, PRERELEASE_GENERA, SMALL
from scanellome_db.visualization import publish as publication


REVISION = "b" * 40


def tree_record(genus, version="2025.3"):
    attributes = {
        "div": 0,
        "species": {"value": "hominid1"},
        "representative": {"value": "Representative"},
        "accession": "AC123456",
    }
    if genus in (GENERA["alpha"], GENERA["beta"], GENERA["gamma"]):
        attributes["group"] = {"value": "A"}
    record = {
        "name": genus,
        "version": version,
        "repVersion": version,
        "revision": REVISION,
        "n": 1,
        "r": 1,
        "unique": 1,
        "species": {"hominid1": 1},
        "json": {
            "version": "v2",
            "meta": {},
            "tree": {"name": "AC123456", "node_attrs": attributes},
        },
        "newick": "(AC123456:0);",
        "fasta": {
            key: base64.b64encode(gzip.compress(value.encode(), mtime=0)).decode()
            for key, value in {
                "aa": ">AC123456\nM\n",
                "codons": ">AC123456\nATG\n",
            }.items()
        },
    }
    if "group" in attributes:
        record["groups"] = {"A": 1}
    return record


def item(genus, version):
    return {
        "genus": genus,
        "version": version,
        "tag": f"{genus}_{version}",
        "path": f"FASTA/{genus}_{version}.fasta",
        "data": b">AC123456\nATGTAA\n",
        "records": {"AC123456": ("ATGTAA", {})},
    }


def tree_html(record):
    return '<script type="application/json" id="payload">' + json.dumps(
        {"sets": {record["name"].lower(): record}}
    ) + "</script>"


def catalog(records, versions=None, *, installed=True):
    versions = versions or {}
    links = "".join(
        f'<a href="https://github.com/Laubscher/Anelloviruses/releases/tag/'
        f'{genus}_{versions.get(genus, "2025.3")}">{genus}_{versions.get(genus, "2025.3")}</a>'
        for genus in ("Anellovirus", *PRERELEASE_GENERA)
    )
    cards = "".join(
        f'<a href="phylogeny/{key}.html" data-key="{key}">{row["name"]}'
        f'<small>{row["version"]}</small></a>'
        for key, row in records.items()
    )
    return "<html><head>" + (publication.MARKER if installed else "") + "</head>" + links + cards + "</html>"


@pytest.fixture
def pages(tmp_path, monkeypatch):
    folder = tmp_path / "pages"
    (folder / "phylogeny").mkdir(parents=True)
    (folder / "assets/fonts").mkdir(parents=True)
    for relative in ("bgT.jpg", "blue.png", "assets/fonts/AdventPro-Medium.ttf"):
        (folder / relative).write_bytes(b"asset")
    for name in ("reader.js", "viewer-source.zip"):
        (folder / "phylogeny" / name).write_bytes(b"existing viewer")

    def render(folder, mode, sets, slug="", index="", *, assets=None, cached_comparison=None):
        if mode == "tree":
            return tree_html(sets[slug])
        assert mode == "catalog"
        versions = {
            genus: tag.split("_", 1)[1]
            for genus, (tag, _) in publication.release_tags(index).items()
        }
        return catalog(sets, versions, installed=False)

    monkeypatch.setattr(publication, "render", render)
    return folder


def install(pages, extra=()):
    records = {genus.lower(): tree_record(genus) for genus in SMALL}
    records.update({row["name"].lower(): row for row in extra})
    for key, row in records.items():
        (pages / "phylogeny" / f"{key}.html").write_text(tree_html(row))
    return records


def test_reviewed_initial_seed_stays_six_genera():
    assert set(publication.initial()) == {genus.lower() for genus in SMALL}


def test_first_alpha_tree_adds_a_page_and_catalog_link(pages, monkeypatch, tmp_path):
    records = install(pages)
    genus = GENERA["alpha"]
    request = item(genus, "2026.1")
    calls = []

    def build(value, revision, repo):
        calls.append((value["tag"], revision))
        return tree_record(value["genus"], value["version"])

    monkeypatch.setattr(publication, "build", build)
    index, files, errors = publication.plan(
        pages, catalog(records, {genus: "2026.1"}), [request], REVISION, False, tmp_path
    )
    assert errors == []
    assert calls == [(request["tag"], REVISION)]
    assert publication.payload(files["phylogeny/alphatorquevirus.html"].decode())["alphatorquevirus"]["version"] == "2026.1"
    assert index.count('href="phylogeny/alphatorquevirus.html"') == 1
    assert 'href="phylogeny/betatorquevirus.html"' not in index
    assert 'href="phylogeny/gammatorquevirus.html"' not in index
    for genus in SMALL:
        assert index.count(f'href="phylogeny/{genus.lower()}.html"') == 1


def test_versions_are_numeric_independent_and_latest_per_genus(pages, monkeypatch, tmp_path):
    alpha, beta = GENERA["alpha"], GENERA["beta"]
    records = install(pages, [tree_record(alpha, "2026.2"), tree_record(beta, "2027.1")])
    requests = [item(alpha, "2026.10"), item(beta, "2027.4"), item(alpha, "2026.3")]
    calls = []

    def build(value, revision, repo):
        calls.append(value["tag"])
        return tree_record(value["genus"], value["version"])

    monkeypatch.setattr(publication, "build", build)
    _, files, errors = publication.plan(
        pages, catalog(records, {alpha: "2026.10", beta: "2027.4"}), requests, REVISION, False, tmp_path
    )
    assert errors == []
    assert set(calls) == {f"{alpha}_2026.10", f"{beta}_2027.4"}
    assert len(calls) == 2
    for genus, version in ((alpha, "2026.10"), (beta, "2027.4")):
        key = genus.lower()
        assert publication.payload(files[f"phylogeny/{key}.html"].decode())[key]["version"] == version


def test_old_run_cannot_downgrade_a_published_tree(pages, monkeypatch, tmp_path):
    alpha = GENERA["alpha"]
    records = install(pages, [tree_record(alpha, "2026.10")])
    original = catalog(records, {alpha: "2026.10"})

    def unexpected(*args):
        pytest.fail("An older tree must not be rebuilt")

    monkeypatch.setattr(publication, "build", unexpected)
    index, files, errors = publication.plan(
        pages, original, [item(alpha, "2026.2")], REVISION, False, tmp_path
    )
    assert errors == []
    assert "phylogeny/alphatorquevirus.html" not in files
    assert publication.release_tags(index)[alpha][0] == f"{alpha}_2026.10"


@pytest.mark.parametrize("already_published", [False, True])
def test_build_failure_retains_existing_tree_or_leaves_new_genus_absent(
    pages, monkeypatch, tmp_path, already_published
):
    alpha = GENERA["alpha"]
    records = install(pages, [tree_record(alpha, "2026.1")] if already_published else [])
    path = pages / "phylogeny/alphatorquevirus.html"
    previous = path.read_bytes() if path.exists() else None

    def failing(*args):
        raise ValueError("ORF1 requires review")

    monkeypatch.setattr(publication, "build", failing)
    index, files, errors = publication.plan(
        pages, catalog(records, {alpha: "2026.2"}), [item(alpha, "2026.2")], REVISION, False, tmp_path
    )
    assert len(errors) == 1 and "ORF1 requires review" in errors[0]
    assert "phylogeny/alphatorquevirus.html" not in files
    if already_published:
        assert path.read_bytes() == previous
        assert index.count('href="phylogeny/alphatorquevirus.html"') == 1
    else:
        assert not path.exists()
        assert 'href="phylogeny/alphatorquevirus.html"' not in index


def test_bootstrap_keeps_six_reviewed_trees_without_building_large_genera(pages, monkeypatch, tmp_path):
    seed = {genus.lower(): tree_record(genus) for genus in SMALL}
    monkeypatch.setattr(publication, "initial", lambda: copy.deepcopy(seed))

    def unexpected(*args):
        pytest.fail("UI refresh must not construct a new genus tree")

    monkeypatch.setattr(publication, "build", unexpected)
    index, files, errors = publication.plan(
        pages, catalog({}, installed=False), [], REVISION, True, tmp_path
    )
    assert errors == []
    assert {path for path in files if path.endswith(".html")} == {
        f"phylogeny/{genus.lower()}.html" for genus in SMALL
    }
    for genus in (GENERA["alpha"], GENERA["beta"], GENERA["gamma"]):
        assert f'href="phylogeny/{genus.lower()}.html"' not in index


def test_bootstrap_preserves_existing_optional_genus_when_catalog_marker_is_missing(pages, monkeypatch, tmp_path):
    alpha = GENERA["alpha"]
    record = tree_record(alpha, "2026.4")
    (pages / "phylogeny/alphatorquevirus.html").write_text(tree_html(record))
    seed = {genus.lower(): tree_record(genus) for genus in SMALL}
    monkeypatch.setattr(publication, "initial", lambda: copy.deepcopy(seed))
    index, files, errors = publication.plan(
        pages, catalog({alpha.lower(): record}, {alpha: "2026.4"}, installed=False),
        [], REVISION, True, tmp_path
    )
    assert errors == []
    assert publication.payload(files["phylogeny/alphatorquevirus.html"].decode()) == {alpha.lower(): record}
    assert index.count('href="phylogeny/alphatorquevirus.html"') == 1


@pytest.mark.parametrize("genus", [GENERA["omega"], GENERA["epsilon"], GENERA["zeta"], "Anellovirus"])
def test_global_only_genera_do_not_create_individual_tree_pages(pages, monkeypatch, tmp_path, genus):
    records = install(pages)
    original = catalog(records)

    def unexpected(*args):
        pytest.fail("Global-only genera are outside individual tree publication")

    monkeypatch.setattr(publication, "build", unexpected)
    index, files, errors = publication.plan(
        pages, original, [item(genus, "2026.1")], REVISION, False, tmp_path
    )
    assert (index, files, errors) == (original, {}, [])


def test_render_failure_does_not_replace_old_tree_or_discard_other_successes(pages, monkeypatch, tmp_path):
    alpha, beta = GENERA["alpha"], GENERA["beta"]
    records = install(pages, [tree_record(alpha, "2026.1")])
    previous = (pages / "phylogeny/alphatorquevirus.html").read_bytes()
    standard_render = publication.render

    def render(folder, mode, sets, slug="", index="", *, assets=None, cached_comparison=None):
        if mode == "tree" and slug == alpha.lower() and sets[slug]["version"] == "2026.2":
            raise ValueError("Invalid comparison data")
        return standard_render(folder, mode, sets, slug, index, assets=assets, cached_comparison=cached_comparison)

    monkeypatch.setattr(publication, "render", render)
    monkeypatch.setattr(publication, "build", lambda value, revision, repo: tree_record(value["genus"], value["version"]))
    index, files, errors = publication.plan(
        pages, catalog(records, {alpha: "2026.2", beta: "2027.1"}),
        [item(alpha, "2026.2"), item(beta, "2027.1")], REVISION, False, tmp_path
    )
    assert len(errors) == 1 and "Invalid comparison data" in errors[0]
    if "phylogeny/alphatorquevirus.html" in files:
        assert publication.payload(files["phylogeny/alphatorquevirus.html"].decode()) == {alpha.lower(): records[alpha.lower()]}
    assert (pages / "phylogeny/alphatorquevirus.html").read_bytes() == previous
    assert publication.payload(files["phylogeny/betatorquevirus.html"].decode())["betatorquevirus"]["version"] == "2027.1"
    assert index.count('href="phylogeny/betatorquevirus.html"') == 1
