from copy import deepcopy
from pathlib import Path
import json

import pytest

from scanellome_db import start_alerts
from scanellome_db.candidate_pages import _eligible, encoded, read_fasta, sha256
from scanellome_db.github_auth import refresh_pages
from test_candidate_pages import GENUS, apply_plan, make_plan, pages, payload, snapshot_bundle, snapshot_tree


def test_alternative_starts_are_specific_to_both_species_and_codon():
    known = start_alerts.known_starts(Path(__file__).resolve().parents[1])
    assert {(GENUS + "_homin27", "ACG"), (GENUS + "_homin29", "ACG")} <= known
    species = GENUS + "_homin29"
    data = {k: (codon + "ATG" + "CAA"*598 + "TAA", {"SPECIES": label, "GROUP": "1"})
            for k, codon, label in (("a", "ATG", species), ("b", "ACG", species),
                                    ("c", "ACG", GENUS + "_homin1"), ("d", "GTG", species),
                                    ("e", "ACG", "test"), ("f", "ACG", "test"))}
    members = {key: dict(sequence_sha256=sha256(seq.encode()), status="eligible", representative="c")
               for key, (seq, _) in data.items()}
    members["e"]["status"] = "excluded"
    members["f"]["sequence_sha256"] = "0"*64
    alerts = start_alerts.collect(data, _eligible(GENUS, data, members), known, members)
    assert set(alerts) == {"c", "d"}
    assert alerts["c"]["representative"] and not alerts["d"]["representative"]
    assert alerts["c"]["options"] == [dict(start_nt=4, codon="ATG", preview="M" + "Q"*14)]
    assert not list(start_alerts.alternatives("ACGATGTAA", "short"))
    assert not list(start_alerts.alternatives("ACGATG" + "CAA"*598 + "TAGTAA", "stop"))


def test_alerts_render_on_existing_and_future_snapshots_without_creating_holds(pages, tmp_path):
    bundle = snapshot_bundle()
    files, state = bundle["files"], bundle["state"]
    raw = files["all_sequences.fasta"].replace(b"ATGCCCTAA", b"ACGCCCTAA")
    records = read_fasta(raw, GENUS)
    key = "XY100002"
    meta = json.loads(files["members.json"])
    meta[key]["sequence_sha256"] = sha256(records[key][0].encode())
    snapshot = json.loads(files["tree_snapshot.json"])
    snapshot["sha256"] = sha256(raw)
    files.update({"all_sequences.fasta":raw, "members.json":encoded(meta), "tree_snapshot.json":encoded(snapshot)})
    for name in ("all_sequences.fasta", "members.json", "tree_snapshot.json"):
        state[name.split(".")[0]+"_sha256"] = sha256(files[name])
    files["state.json"] = encoded(state)
    bundle["state_sha256"] = sha256(files["state.json"])
    before = deepcopy(bundle)
    result = make_plan(pages, bundle, {"groups": {g:snapshot_tree(bundle,g) for g in ("A","B")}})
    assert bundle == before
    review = "candidates/alphatorquevirus/review.html"
    a, b = ("candidates/alphatorquevirus-"+group+".html" for group in ("a","b"))
    def alerts(doc):
        return payload(doc)["sets"][GENUS.lower()]["curation_context"].get("start_alerts", {})
    assert alerts(result[a]) == {key:"ACG"} and alerts(result[b]) == {}
    assert b'?start_alert=XY100002"' in result[review] and b'Open <b>0</b>' in result[review]
    assert result["candidates/alphatorquevirus/review.json"] == before["files"]["review.json"]
    apply_plan(pages, result)
    cfg = tmp_path/"config"/"alternative_starts.tsv"
    cfg.parent.mkdir()
    cfg.write_text("species\tcodon\tsource\nAlphatorquevirus_homin1\tACG\ttest\n")
    current = {GENUS: files["state.json"]}
    changed = refresh_pages(pages, current_states=current, repo=tmp_path)
    assert alerts(changed[a]) == {} and b'id="startAlerts"' not in changed[review]
    apply_plan(pages, changed)
    cfg.unlink()
    refreshed = refresh_pages(pages, current_states=current, repo=tmp_path)
    assert alerts(refreshed[a]) == {key:"ACG"} and b'id="startAlerts"' in refreshed[review]
    stale = refresh_pages(pages, current_states={GENUS:b"newer"}, repo=tmp_path)
    assert b'id="startAlerts"' not in stale[review]
    assert "curation_context" not in payload(stale[a])["sets"][GENUS.lower()]


def test_config_disallows_blanket_and_duplicate_exceptions(tmp_path):
    cfg = tmp_path / "config" / "alternative_starts.tsv"
    cfg.parent.mkdir()
    for line in ("*\tACG\tnote", "Betatorquevirus_homini1\tATG\tnote",
                 "Betatorquevirus_homini1\tACG\t", "Betatorquevirus_homini1\tACG\tnote"):
        cfg.write_text("species\tcodon\tsource\n" + (line + "\n")*2)
        with pytest.raises(ValueError):
            start_alerts.known_starts(tmp_path)
