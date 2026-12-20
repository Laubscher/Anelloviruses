"""Candidate refreshes may only reuse a completed export on the same inputs."""
import json
import shutil

import pytest

from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.registry import migrate_bytes


GENUS = "Hetorquevirus"


@pytest.fixture
def registered(repo):
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    return repo


@pytest.fixture
def completed(registered, tmp_path):
    if not all(shutil.which(tool) for tool in ("cd-hit-est", "cd-hit-est-2d")):
        pytest.skip("CD-HIT unavailable")
    output = tmp_path / "first"
    result = candidate_cycle(registered, [GENUS], output, version="2026.1", refresh_only=True)
    assert result["status"] == "ready", result
    assert candidate_cycle(registered, [GENUS], output, version="2026.1", refresh_only=True) == result
    return output


@pytest.mark.parametrize("change", ["publication", "candidate", "export", "report"])
def test_completed_cycle_refuses_stale_results(registered, completed, change):
    repo = registered
    candidate = repo.root / "candidates" / GENUS
    if change == "publication":
        shutil.copyfile(candidate / "representatives.fasta", repo.fasta / f"{GENUS}_2026.1.fasta")
    elif change == "candidate":
        result = candidate_cycle(repo, [GENUS], completed.parent / "second", version="2026.2", refresh_only=True)
        assert result["status"] == "ready"
    elif change == "export":
        (completed / "representatives" / GENUS / "candidate_sequences.fasta").unlink()
    else:
        (completed / "cycle.json").write_text("{}")
    before = load_candidate(repo, GENUS)["state_sha256"]
    with pytest.raises(ValueError, match="Completed cycle"):
        candidate_cycle(repo, [GENUS], completed, version="2026.1", refresh_only=True)
    assert load_candidate(repo, GENUS)["state_sha256"] == before


def test_candidates_parent_cannot_be_a_cycle_output(registered):
    with pytest.raises(ValueError, match="persistent candidates"):
        candidate_cycle(registered, [GENUS], registered.root / "candidates", refresh_only=True)
    assert not (registered.root / "candidates" / "cycle-plan.json").exists()


@pytest.mark.parametrize("change", ["duplicate", "representatives", "open_review", "eligible_sequences"])
def test_candidate_load_checks_rep_ids_and_counts(registered, completed, change):
    directory = registered.root / "candidates" / GENUS
    state = json.loads((directory / "state.json").read_bytes())
    if change == "duplicate":
        path = directory / "representatives.fasta"
        path.write_bytes(path.read_bytes() * 2)
        state["representatives_sha256"] = sha(path.read_bytes())
    else:
        state["counts"][change] += 1
    (directory / "state.json").write_text(json.dumps(state))
    with pytest.raises(ValueError, match="Candidate (tree record identity|snapshot counts)"):
        load_candidate(registered, GENUS)
