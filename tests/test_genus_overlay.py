import json

import pytest

from scanellome_db.candidate_annotations import annotation_context, export_snapshot
from scanellome_db import group_check
from scanellome_db.candidate_cycle import _tree_snapshot
from scanellome_db.candidate_pages import tree_inputs, validate_state, validate_tree
from scanellome_db.candidate_state import empty_review, sha, snapshot_files
from scanellome_db.config import GENERA, GROUPS
from scanellome_db.core import accession, read_fasta
from scanellome_db.genus_overlay import apply_overlay, overlay_samples
from scanellome_db.identity_store import catalogue
from scanellome_db.registry import Entry, encode
from scanellome_db.visualization.candidate import build_candidate, inspect_candidate
from test_candidate_pages import make_plan, pages, payload
from test_candidate_sequence_trees import tips, tools
from test_group_check import three_groups


ACC = "XY555555"
HOLD = Entry("review", "no_hit", False, False, "unclassified_curation")


def example(repo, genus, *, species="Unclassified", group="n/a"):
    published = repo.fasta / (genus + "_2025.3.fasta")
    (header, seq), = read_fasta(published)
    key = accession(header)
    original = {key: (header, seq)}
    members = {key: dict(representative=key, status="eligible", sequence_sha256=sha(seq.encode()))}
    snapshot = _tree_snapshot(original, original, members, published, empty_review(genus), {})
    (repo.src / "accessions.tsv").write_bytes(encode({ACC: HOLD}))
    path = repo.root / "curation/unclassified/by_genus" / (genus + ".fasta")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(f">{ACC},GENUS={genus},GROUP={group},SPECIES={species},GENOTYPE=n/a,HOST=Example_host,ICTV=False\n{seq}\n")
    return path, members, published.read_bytes(), snapshot


@pytest.mark.parametrize("genus", GENERA.values())
def test_covered_curated_tip_links_without_creating_a_representative_or_species(repo, genus, tmp_path, monkeypatch):
    path, members, original, snapshot = example(repo, genus)
    monkeypatch.setattr(type(repo), "revision", lambda _: "a" * 40)
    sample = dict(country="Ethiopia", source_host="Example host", isolate="Isolate", collection_date="2017")
    source = repo.root / "candidates/Unclassified/samples.json"
    source.parent.mkdir(parents=True)
    source.write_text(json.dumps({ACC + ".1": sample, "AB888888.2": sample}))
    tree, n = apply_overlay(repo, genus, *snapshot)
    assert n == 2 and apply_overlay(repo, genus, tree, n) == (tree, n)
    samples = overlay_samples(repo, tree, {})
    assert samples == {ACC + ".1": sample}
    counts = dict(representatives=1, tree_sequences=2, eligible_sequences=1, open_review=0)
    files, _ = snapshot_files(repo, genus, original, members, empty_review(genus), {},
                              version="2026.2", counts=counts, tree_files=tree, samples=samples)
    state = json.loads(files["state.json"])
    bundle = dict(files=files, state=state, state_sha256=sha(files["state.json"]))
    assert set(validate_state(genus, bundle)) == members.keys() == catalogue(genus, files).keys()
    assert set(annotation_context(genus, bundle)["hosts"]) == members.keys()
    rows, descriptor = tree_inputs(genus, bundle)
    assert descriptor["curation_overlay"] == [ACC]
    assert descriptor["curation_links"] == {ACC: next(iter(members))}
    assert descriptor["groups"] == ({"A": 1, "NA": 1} if genus in GROUPS else {})
    assert rows[ACC][1]["HOST"] == "Example_host"
    out = tmp_path / "export"
    export_snapshot(repo, genus, bundle, out)
    report = inspect_candidate(repo.root, out)
    assert report["ready"] and report["counts"]["species"] == 1
    assert report["counts"]["sequences"] == 2
    path.unlink()
    assert apply_overlay(repo, genus, tree, n) == snapshot


@pytest.mark.parametrize("alias,group", [("alpha", "1"), ("beta", "A"), ("he", "n/a")])
def test_provisional_name_is_visible_on_tree_without_a_new_species(repo, alias, group, tmp_path, monkeypatch):
    genus = GENERA[alias]
    label = "Unclassified-TTV-001A"
    _, members, original, snapshot = example(repo, genus, species=label, group=group)
    tree, n = apply_overlay(repo, genus, *snapshot)
    counts = dict(representatives=1, tree_sequences=n, eligible_sequences=1, open_review=0)
    files, _ = snapshot_files(repo, genus, original, members, empty_review(genus), {},
                              version="2026.2", counts=counts, tree_files=tree)
    state = json.loads(files["state.json"])
    bundle = dict(files=files, state=state, state_sha256=sha(files["state.json"]))
    out = tmp_path / "export"
    export_snapshot(repo, genus, bundle, out)
    tools(monkeypatch)
    code = "A" if genus in GROUPS else None
    result = build_candidate(repo.root, out, tmp_path / "tree", group=code)
    assert label not in result["species"]
    assert tips(result)[ACC]["species"]["value"] == label
    assert tips(result)[ACC]["representative"]["value"] == "Other accession"
    data, descriptor = tree_inputs(genus, bundle)
    validate_tree(result, genus, state, data, snapshot=descriptor, group=code)


def test_overlay_fails_closed_on_duplicates_and_stale_registry(repo):
    genus = GENERA["alpha"]
    path, _, _, snapshot = example(repo, genus)
    text = path.read_text()
    path.write_text(text * 2)
    with pytest.raises(ValueError, match="Duplicate accession"):
        apply_overlay(repo, genus, *snapshot)
    path.write_text(text)
    second = path.with_name("Hetorquevirus.fasta")
    second.write_text(text.replace(genus, "Hetorquevirus"))
    with pytest.raises(ValueError, match="Multiple curation destinations"):
        apply_overlay(repo, genus, *snapshot)
    second.unlink()
    for status in ("excluded", "integrated"):
        entry = Entry(status, "updated", status == "integrated", False, "apply")
        repo.history.write_bytes(encode({ACC: entry}))
        assert apply_overlay(repo, genus, *snapshot) == snapshot


def test_genus_only_tip_is_on_full_tree_but_not_in_editable_clusters(repo, pages):
    genus = GENERA["alpha"]
    path, *_ = example(repo, genus)
    bundle, supplied = three_groups()
    state, files = bundle["state"], bundle["files"]
    # Use the same duplicate as the three-group page fixture, whose tips are nine bases long.
    path.write_text(path.read_text().splitlines()[0] + "\n" + files["representatives.fasta"].decode().splitlines()[1] + "\n")
    tree, count = apply_overlay(repo, genus, files, 4)
    files.update(tree)
    state.update(all_sequences_sha256=sha(tree["all_sequences.fasta"]),
                 tree_snapshot_sha256=sha(tree["tree_snapshot.json"]))
    state["counts"]["tree_sequences"] = count
    files["state.json"] = json.dumps(state).encode()
    bundle["state_sha256"] = sha(files["state.json"])
    data, _ = tree_inputs(genus, bundle)
    raw = supplied["group_review"]
    newick = raw["newick"].replace("XY100002:0.2", f"(XY100002:0.1,{ACC}:0.2)0.88:0.1")
    fasta = group_check.canonical_fasta({k: row[0] for k, row in data.items()})
    raw.update(newick=newick, tree_sha256=sha(newick.encode()), input_sha256=group_check.fingerprint(genus, fasta))
    result = make_plan(pages, bundle, {"group_review": raw})
    assert f'unclassified.html?accession={ACC}&amp;embedded=1'.encode() in result["candidates/alphatorquevirus.html"]
    whole = result["candidates/alphatorquevirus-whole.html"]
    assert b'id="unclassifiedPicker"' in whole and f'<option value="{ACC}">{ACC}</option>'.encode() in whole
    record = payload(result["candidates/alphatorquevirus-whole.html"])["sets"][genus.lower()]
    assert record["curation_context"]["curation_overlay"] == [ACC]
    assert record["n"] == 5 and record["r"] == 3 and len(record["species"]) == 1
    assert ACC not in record["curation_context"]["eligible"]
    assert ACC not in record["annotation_context"]["hosts"]
    assert tips(record)[ACC]["group"]["value"] == "NA"
    assert tips(record)[ACC]["host"]["value"] == "Example_host"


def test_overlay_sample_edits_and_undo_are_local_to_the_projected_version(repo, monkeypatch):
    from scanellome_db.candidate_state import install_candidate, load_candidate
    from scanellome_db.unclassified_curation import SCHEMA, STATE
    from scanellome_db.unclassified_jobs import refresh
    from scanellome_db.visualization.sample_info import enrich_tree

    monkeypatch.setattr(type(repo), "revision", lambda _: "a" * 40)
    genus = GENERA["alpha"]
    path, members, original, (tree, n) = example(repo, genus)
    sample = dict(source_host="Original host", country="Ethiopia", isolate="Original", collection_date="2017")
    version = ACC + ".1"
    source = repo.root / "candidates/Unclassified/samples.json"
    source.parent.mkdir(parents=True)
    source.write_text(json.dumps({version: sample, ACC + ".2": dict(sample, country="Italy")}))
    raw = source.read_bytes()
    native = next(iter(members)) + ".1"
    counts = dict(representatives=1, eligible_sequences=1, tree_sequences=n, open_review=0)
    files, _ = snapshot_files(repo, genus, original, members, empty_review(genus), {},
                              version="2026.2", counts=counts, samples={native: sample}, tree_files=tree)
    install_candidate(repo, genus, files, expected_state_hash=None)

    def save(edits, expected):
        record = dict(version=version, current=dict(metadata=edits))
        registry = dict(schema=SCHEMA, records={ACC: record}, receipts={})
        (repo.root / STATE).write_text(json.dumps(registry))
        assert refresh(repo, genus)
        assert not refresh(repo, genus)
        updated = load_candidate(repo, genus)
        validate_state(genus, updated)
        projected = json.loads(updated["files"]["samples.json"])
        assert projected == {version: expected, native: sample}
        assert source.read_bytes() == raw
        attrs = {"host": {"value": "Example_host"}}
        tip = {"name": ACC, "node_attrs": attrs}
        enrich_tree({"json": {"tree": tip, "meta": {}}}, projected)
        assert all(attrs[k]["value"] == v for k, v in expected.items())
        assert attrs["host"]["value"] == "Example_host"

    save({}, sample)
    save(dict(country="Kenya", date="2021", isolate="Edited", host="Example host"),
         dict(sample, country="Kenya", collection_date="2021", isolate="Edited"))
    save({}, sample)
    path.unlink()
    assert refresh(repo, genus)
    assert json.loads(load_candidate(repo, genus)["files"]["samples.json"]) == {native: sample}
    assert source.read_bytes() == raw


def test_manual_sample_without_an_original_preserves_unknown_source_host(repo):
    from scanellome_db.unclassified_curation import SCHEMA, STATE

    genus = GENERA["he"]
    _, _, _, snapshot = example(repo, genus)
    tree, _ = apply_overlay(repo, genus, *snapshot)
    record = dict(version=ACC, current=dict(metadata=dict(date="2026", country="India")))
    (repo.root / STATE).write_text(json.dumps(dict(schema=SCHEMA, records={ACC: record}, receipts={})))
    assert overlay_samples(repo, tree, {}) == {ACC: dict(source_host="NA", country="India", collection_date="2026")}


def test_recovery_only_dispatches_outdated_projected_genera(tmp_path):
    from scanellome_db.unclassified_jobs import stale_projections
    targets = [GENERA[k] for k in ("alpha", "beta", "he", "gamma")]
    catalog = {"genera": {}}
    for genus in targets:
        folder = tmp_path / "candidates" / genus
        folder.mkdir(parents=True)
        overlays = [] if genus == GENERA["gamma"] else [ACC]
        (folder / "tree_snapshot.json").write_text(json.dumps({"curation_overlay": overlays}))
        (folder / "state.json").write_bytes(b"new")
        catalog["genera"][genus] = {"state_sha256": sha(b"new" if genus == GENERA["he"] else b"old"),
                                     "tree_status": "current"}
    assert stale_projections(tmp_path, targets, catalog) == set(targets[:2])
    assert stale_projections(tmp_path, [GENERA["he"]], catalog) == set()


def test_genus_candidates_cluster_without_moving_the_source_or_publishing_species(repo, tmp_path):
    import subprocess
    from scanellome_db.candidate_cycle import candidate_cycle
    from scanellome_db.candidate_state import load_candidate
    from scanellome_db.unclassified_jobs import refresh
    from scanellome_db.registry import migrate_bytes, parse
    from test_candidate_cycle import have_tools
    have_tools()
    genus = GENERA["he"]
    published = (repo.fasta / (genus + "_2025.3.fasta")).read_bytes()
    rows = parse(migrate_bytes(repo.root))
    second = "XY555556"
    (repo.src / "accessions.tsv").write_bytes(encode({**rows, ACC: HOLD, second: HOLD}))
    before = repo.history.read_bytes()
    path = repo.root / "curation/unclassified/by_genus" / (genus + ".fasta")
    path.parent.mkdir(parents=True)
    def block(key):
        return (f">{key},GENUS={genus},GROUP=n/a,SPECIES=Unclassified,GENOTYPE=n/a,HOST=Example_host,ICTV=False\n"
                + "ATG" + "GAT" * 598 + "TAA\n")
    path.write_text(block(second) + block(ACC))
    for args in (["init", "-q"], ["add", "."], ["-c", "user.name=Test", "-c",
                  "user.email=test@example.invalid", "commit", "-qm", "Candidate baseline"]):
        subprocess.run(["git", *args], cwd=repo.root, check=True)
    first = candidate_cycle(repo, ["he"], tmp_path / "first", version="2026.2", refresh_only=True)
    assert first["status"] == "ready", first
    b = load_candidate(repo, genus)
    assert b["state"]["counts"]["representatives"] == 2
    f = b["files"]
    assert f["representatives.fasta"].startswith(published)
    assert json.loads(f["tree_snapshot.json"])["curation_links"] == {ACC: ACC, second: ACC}
    assert f["representatives.fasta"].endswith(block(ACC).encode())
    assert (repo.root / "candidates" / (genus + "_2026.2.fasta")).read_bytes() == f["representatives.fasta"]
    assert not refresh(repo, genus)
    result = candidate_cycle(repo, ["he"], tmp_path / "again", refresh_only=True)
    assert result["status"] == "ready" and load_candidate(repo, genus)["state_sha256"] == b["state_sha256"]
    path.write_text(block(second))
    assert refresh(repo, genus)
    assert load_candidate(repo, genus)["files"]["representatives.fasta"].endswith(block(second).encode())
    path.write_text(block(ACC) + block(second))
    assert refresh(repo, genus)
    assert json.loads(load_candidate(repo, genus)["files"]["tree_snapshot.json"])["curation_links"] == {
        ACC: second, second: second}
    path.unlink()
    assert refresh(repo, genus)
    assert load_candidate(repo, genus)["files"]["representatives.fasta"] == published
    assert repo.history.read_bytes() == before
