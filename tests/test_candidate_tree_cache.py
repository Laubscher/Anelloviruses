"""Genotype edits reuse a tree only after proving its biological inputs unchanged."""

import base64
from copy import deepcopy
import gzip
import hashlib
import json

import pytest

from scanellome_db.candidate_pages import record_hashes
from scanellome_db.candidate_tree_cache import reuse_candidate
from scanellome_db.candidate_trees import build_previews
from scanellome_db.core import read_fasta, records, write_fasta
from scanellome_db.visualization import candidate
from scanellome_db.visualization.comparisons import comparisons
from test_candidate_sequence_trees import all_sequences, tips, tools
from test_candidate_tree import export, snapshot


def page(pages, group, value):
    path = pages / "candidates" / ("alphatorquevirus-" + group.lower() + ".html")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('<script id="payload">' + json.dumps({"sets": {"alphatorquevirus": value}}) + '</script>')
    return path


@pytest.fixture
def cached(repo, export, tmp_path, monkeypatch):
    all_sequences(export)
    attempted = tools(monkeypatch)
    monkeypatch.setattr("scanellome_db.visualization.render_pages.render_preview", lambda record, **kwargs: "preview")
    pages = tmp_path / "previous-pages"
    trees = {}
    for group in ("A", "F"):
        tree = candidate.build_candidate(repo.root, export, tmp_path / ("old-" + group), group=group)
        _report, (fasta, _metadata, _stats, annotations) = candidate._inspect(repo.root, export, group=group)
        tree["candidate_snapshot"] = {
            "group": group, "state_sha256": "b" * 64, "generation": 1,
            "producer_commit": "a" * 40,
            "records": record_hashes({key: (seq, annotations[key]) for key, seq in records(fasta.decode())}),
        }
        tree["revision"] = tree["provenance"]["revision"] = "a" * 40
        tree["annotation_context"] = {"obsolete": True}
        tree["candidate_publication"] = {"generation": 1, "status": "current"}
        page(pages, group, tree)
        trees[group] = tree
    attempted.clear()
    return pages, trees, attempted


def change_export(folder, transform):
    for filename in ("representatives.preview.fasta", "candidate_sequences.fasta"):
        path = folder / filename
        write_fasta(path, [transform(header, sequence) for header, sequence in read_fasta(path)])
    path = folder / "run.json"
    manifest = json.loads(path.read_bytes())
    manifest["candidate_tree"]["sha256"] = hashlib.sha256((folder / "candidate_sequences.fasta").read_bytes()).hexdigest()
    path.write_text(json.dumps(manifest))


def genotype(header, sequence):
    if header.startswith(("XY123451,", "XZ123451,")):
        header = header.replace("GENOTYPE=n/a", "GENOTYPE=A1")
    return header, sequence


def test_genotype_refresh_preserves_alignment_topology_and_mutations(repo, export, cached, tmp_path):
    pages, trees, attempted = cached
    change_export(export, genotype)
    before = snapshot(pages), snapshot(export), snapshot(repo.root)
    output = tmp_path / "updated"
    result = build_previews(repo, export, output, reuse_pages=pages)
    assert [row["reused_tree"] for row in result["exports"]] == [True, True]
    assert not attempted
    assert before == (snapshot(pages), snapshot(export), snapshot(repo.root))
    for group, old in trees.items():
        folder = output / "Alphatorquevirus_2026.1.rc2" / ("group-" + group)
        updated = json.loads((folder / "tree.json").read_bytes())
        assert updated["newick"] == old["newick"]
        assert updated["fasta"] == old["fasta"]
        assert comparisons(updated) == comparisons(old)
        old_topology = deepcopy(old["json"]["tree"])
        pending = [old_topology]
        while pending:
            node = pending.pop()
            pending.extend(node.get("children", []))
            if node["name"] in {"XY123451", "XZ123451"}:
                node["node_attrs"]["genotype"] = {"value": "A1"}
        assert updated["json"]["tree"] == old_topology
        assert updated["preview"]["reused_tree"] is True
        assert updated["provenance"]["reused_tree"]["revision"] == "a" * 40
        assert updated["provenance"]["reused_tree"]["state_sha256"] == "b" * 64
        assert not {"candidate_snapshot", "candidate_publication", "annotation_context"} & set(updated)
        assert json.loads((folder / "inputs.json").read_bytes())["tree_status"] == "reused"
        assert (folder / "tree.nwk").read_text() == old["newick"]
        for name in ("aa", "codons"):
            assert (folder / ("aligned-" + name + ".fasta")).read_bytes() == gzip.decompress(base64.b64decode(old["fasta"][name]))
    updated_a = json.loads((output / "Alphatorquevirus_2026.1.rc2/group-A/tree.json").read_bytes())
    assert tips(updated_a)["XY123451"]["genotype"]["value"] == "A1"
    assert updated_a["proposed_metadata"]["XZ123451"]["GENOTYPE"] == "A1"


@pytest.mark.parametrize("change", ["terminal_stop", "dna", "host", "species"])
def test_changed_biological_input_rebuilds_only_affected_group(repo, export, cached, tmp_path, change):
    pages, _trees, attempted = cached

    def transform(header, sequence):
        if header.startswith("XY123451,"):
            if change == "terminal_stop":
                sequence = sequence[:-3] + "TAG"
            elif change == "dna":
                sequence = sequence[:3] + "GGC" + sequence[6:]
            elif change == "host":
                header = header.replace("HOST=Homo_sapiens", "HOST=Pan_troglodytes")
            else:
                header = header.replace("SPECIES=Alphatorquevirus_homin1", "SPECIES=Alphatorquevirus_homin999")
        return header, sequence

    change_export(export, transform)
    output = tmp_path / change
    result = build_previews(repo, export, output, reuse_pages=pages)
    if change == "host":
        assert not attempted and all(item.get("reused_tree") for item in result["exports"])
        updated = json.loads((output / "Alphatorquevirus_2026.1.rc2/group-A/tree.json").read_bytes())
        assert tips(updated)["XY123451"]["host"]["value"] == "Pan_troglodytes"
        assert updated["proposed_metadata"]["XY123451"]["HOST"] == "Pan_troglodytes"
        return
    assert len(attempted) == 1
    assert set(attempted[0]) == {"XY123451", "XY123453", "XZ123451"}
    assert not result["exports"][0].get("reused_tree")
    assert result["exports"][1]["reused_tree"]


@pytest.mark.parametrize("damage", ["missing_hashes", "wrong_hash", "wrong_projection", "truncated_gzip", "host_tip", "representative", "status", "tip_set", "object", "nested_object", "missing_file"])
def test_invalid_cache_returns_miss_without_partial_output(repo, export, cached, tmp_path, damage):
    pages, trees, _attempted = cached
    old = deepcopy(trees["A"])
    if damage == "missing_hashes":
        old.pop("candidate_snapshot")
    elif damage == "wrong_hash":
        old["candidate_snapshot"]["records"]["XY123451"] = "0" * 64
    elif damage == "wrong_projection":
        content = gzip.decompress(base64.b64decode(old["fasta"]["codons"]))
        content = content.replace(b"ATG", b"GCG", 1)
        old["fasta"]["codons"] = base64.b64encode(gzip.compress(content)).decode()
    elif damage == "truncated_gzip":
        old["fasta"]["aa"] = base64.b64encode(gzip.compress(b"broken")[:-4]).decode()
    elif damage == "host_tip":
        tips(old)["XY123451"]["host"]["value"] = "Pan_troglodytes"
    elif damage == "representative":
        tips(old)["XY123451"]["representative"]["value"] = "Other accession"
    elif damage == "status":
        tips(old)["XY123451"]["candidate_status"]["value"] = "New candidate representative"
    elif damage == "tip_set":
        old["json"]["tree"]["children"].pop()
    elif damage == "object":
        old = []
    elif damage == "nested_object":
        old["preview"] = []
    path = page(pages, "A", old)
    if damage == "missing_file":
        path.unlink()
    output = tmp_path / "miss"
    assert reuse_candidate(repo.root, export, output, pages, group="A") is None
    assert not output.exists()


def test_cache_miss_falls_back_without_blocking_other_groups(repo, export, cached, tmp_path):
    pages, _trees, attempted = cached
    page(pages, "A", [])
    summary = build_previews(repo, export, tmp_path / "fallback", reuse_pages=pages)
    assert [(row["group"], row["status"]) for row in summary["exports"]] == [("A", "ready"), ("F", "ready")]
    assert len(attempted) == 1
    assert not summary["exports"][0].get("reused_tree")
    assert summary["exports"][1]["reused_tree"]


def test_cached_preview_clears_publication_data_and_uses_current_exemplars(repo, export, cached, tmp_path, monkeypatch):
    from scanellome_db.visualization.full_tree import review_coloring

    pages, trees, attempted = cached
    old = trees["A"]
    old["curation_context"] = {"state_sha256": "b" * 64}
    old["exemplars"] = ["XY123451"]
    review_coloring(old["json"], {"status": "assessed", "flags": [{"accessions": ["XY123451"]}]})
    page(pages, "A", old)
    (repo.root / "config/ictv_exemplars.tsv").write_text(
        "genus\tictv_species\taccession\taction\treplaces\treason\n"
        "Alphatorquevirus\tAlphatorquevirus homin1\tXY123453\tprefer\t\tapproved\n"
    )
    rendered = []

    def render(record, *, cached_comparison):
        assert cached_comparison == comparisons(record)
        rendered.append(record)
        return "preview"

    monkeypatch.setattr("scanellome_db.visualization.render_pages.render_preview", render)
    build_previews(repo, export, tmp_path / "reuse", reuse_pages=pages)
    assert not attempted and len(rendered) == 2
    current = rendered[0]
    assert "curation_context" not in current
    assert current["exemplars"] == ["XY123453"]
    assert "group_review" not in current["json"]["meta"].get("filters", [])
    assert all("group_review" not in attrs for attrs in tips(current).values())
    assert "exemplars" not in rendered[1]

    fresh = candidate.build_candidate(repo.root, export, tmp_path / "fresh", group="A")
    assert fresh["exemplars"] == current["exemplars"]
