from copy import deepcopy
from html import unescape
import json
import re

import pytest

from scanellome_db import representatives, terminal_qc
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_pages import render_review
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import read_fasta, write_fasta
from scanellome_db.review_alignment import comparisons
from test_candidate_cycle import registered, have_tools
from test_multiple_species_tree import sample, NO_HIT, ACC
from test_review_alignment import GENUS, example
from test_review_edit_ui import EDIT, END, run_node


@pytest.mark.parametrize("offsets,label", [
    ([-30, -31, -32, 0, 0], "long_n_terminus"),
    ([-30, -30, -29, 0, 0], "no_signal"),
    ([-30, -30], "insufficient_peers"),
    ([30, 30, 30], "short_n_terminus"),
])
def test_start_consensus(offsets, label):
    pairs = [terminal_qc.Pair(str(i), dt, 0, 0) for i, dt in enumerate(offsets)]
    assert terminal_qc.classify(pairs)[0] == label


def test_only_current_targets_are_queried(repo, tmp_path, monkeypatch):
    (header, seq), = read_fasta(repo.fasta / (GENUS + "_2025.3.fasta"))
    current = {key: (key + "," + header.split(",", 1)[1], seq) for key in ("old", "new", "held")}
    current["other"] = (header.replace("hominid1", "hominid2"), seq[:-1])
    initial = deepcopy(current)
    def neighbors(queries, refs, dna):
        assert queries == ["new"]
        assert set(refs) == {"old", "new"}
        yield "new", []
    monkeypatch.setattr(terminal_qc, "_neighbors", neighbors)
    for targets in ({"new"}, set()):
        result = terminal_qc.screen(tmp_path, current, {}, {"held"}, {"new"}, 1, targets)
        assert result["records"] == len(targets) and not result["alerts"]
    assert current == initial


def test_metadata_change_does_not_reopen_an_approved_record(registered, tmp_path, monkeypatch):
    have_tools()
    genus = "Hetorquevirus"
    folder = registered.src / f"db_{genus}-NA/{genus}-hominid1"
    original, = folder.glob("*.fasta")
    (_, seq), = read_fasta(original)
    acc = "XY123459"
    file = folder / (acc + ".fasta")
    write_fasta(file, [(acc, seq)])
    previous = representatives.screen
    checks = []
    def screen(*args):
        checks.append(set(args[-1]))
        return previous(*args)
    monkeypatch.setattr(representatives, "screen", screen)
    def update(tag):
        result = candidate_cycle(registered, ["he"], tmp_path / tag, refresh_only=True)
        assert result["status"] == "ready", result
    update("one")
    assert checks[-1] == {acc}
    before = load_candidate(registered, genus)
    file = file.rename(folder / (acc + ".Pt.fasta"))
    update("metadata")
    after = load_candidate(registered, genus)
    assert checks[-1] == set()
    assert before["files"]["review.json"] == after["files"]["review.json"]
    assert b"Pan_troglodytes" in after["files"]["all_sequences.fasta"]
    write_fasta(file, [(acc, seq[:-6] + "CAGTAA")])
    update("changed")
    assert checks[-1] == {acc}


def test_verified_species_count_and_incomplete_snapshot():
    bundle, (key, row) = example()
    row["headers"] = [row["accession"] + ",GENUS=" + GENUS + ",SPECIES=" + GENUS + "_homin1"]
    files = bundle["files"]
    raw = b"\n".join(files["all_sequences.fasta"].splitlines()[:2]) + b"\n"
    files["review.json"] = json.dumps(dict(genus=GENUS, records={key: row})).encode()
    bundle["state"]["review_sha256"] = sha(files["review.json"])
    files["all_sequences.fasta"] = raw
    assert "peer_count" not in comparisons(GENUS, bundle, [(key, row)])[key]
    bundle["state"]["all_sequences_sha256"] = sha(raw)
    page = render_review(GENUS, bundle)
    view = json.loads(unescape(re.search('data-alignment="([^"]+)"', page)[1]))
    assert view["peer_count"] == 1 and view["species"] == "homin1"
    assert 'data-species="homin1"' in page


def test_only_verified_assignments_have_controls():
    bundle, _, key = sample()
    before = deepcopy(bundle)
    def page():
        return render_review(GENUS, bundle, [NO_HIT], [ACC])
    assert page().count('data-assignment="') == 2
    assert f'data-assignment="{key}"' in page()
    assert bundle == before
    bundle["files"]["members.json"] += b" "
    assert 'data-assignment="' not in page()
    bundle.pop("state_sha256")
    assert 'data-assignment="' not in page()


def test_missing_host_requires_a_selection_and_cannot_overwrite():
    assert run_node(EDIT + r"""
 const host='Pan_troglodytes';
 assert.throws(()=>curationSelection(curation,{...edit,host}),/cannot change/);
 curation.edit_hosts=[host];
 curation.review_edits[key].needs_host='true';
 assert.throws(()=>curationSelection(curation,edit),/choose a host/i);
 assert.throws(()=>curationSelection(curation,{...edit,host:'NA'}),/choose a host/i);
 assert.equal(curationSelection(curation,{...edit,host}).host,host);
""" + END)["passed"]


@pytest.mark.parametrize("flags", [
    ["missing_ictv_status"], ["reference_review=XY300004"],
    ["candidate_qc:long_n_terminus", "missing_ictv_status"],
])
def test_metadata_holds_allow_a_local_draft_only(flags):
    bundle, (key, row) = example()
    row["reasons"] = flags
    files = bundle["files"]
    files["review.json"] = json.dumps(dict(genus=GENUS, records={key: row})).encode()
    bundle["state"]["review_sha256"] = sha(files["review.json"])
    page = render_review(GENUS, bundle)
    assert f'data-draft="{key}"' in page
    assert 'class="edit ui">Edit draft' in page and 'data-alignment="' in page
    assert 'data-assignment="' not in page and 'data-remove="' not in page
    files[row["sequence_file"]] += b" "
    assert 'data-draft="' not in render_review(GENUS, bundle)


def test_tied_choice_is_not_sent_to_disconnected_state():
    bundle, _, _ = sample()
    bundle["published_choices"] = {"no_hit_hosts": ["Pan_troglodytes"]}
    page = render_review(GENUS, bundle, [NO_HIT], [ACC])
    context = json.loads(unescape(re.search('data-assign="([^"]+)"', page)[1]))
    assert context["no_hit_hosts"] == ["Pan_troglodytes"]
    bundle.pop("state_sha256")
    disabled = render_review(GENUS, bundle, [NO_HIT], [ACC])
    assert 'data-assignment="' not in disabled
    assert 'data-original="' not in disabled


def test_correction_history_only_links_the_checked_counterpart():
    bundle, (key, row) = example()
    row["status"] = "superseded"
    files = bundle["files"]
    raw = files["all_sequences.fasta"].replace(b"XY122000", row["accession"].encode())
    files["all_sequences.fasta"] = raw
    bundle["state"]["all_sequences_sha256"] = sha(raw)
    row["resolution"] = dict(action="correct_orf1", request_id="check", accession=row["accession"],
                             note="Source <reviewed>", revised_sha256=sha(raw.splitlines()[1]))
    files["review.json"] = json.dumps(dict(genus=GENUS, records={key: row})).encode()
    bundle["state"]["review_sha256"] = sha(files["review.json"])
    page = render_review(GENUS, bundle)
    assert "ORF1 corrected" in page and "Source &lt;reviewed&gt;" in page
    assert row["accession"] + "_current_ORF1.fasta" in page
    files["all_sequences.fasta"] += b"A"
    assert row["accession"] + "_current_ORF1.fasta" not in render_review(GENUS, bundle)
