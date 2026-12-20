"""Check assignment batches at the separate, dependency-free persistence step."""

import json

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_cycle import _build_genus
from scanellome_db.candidate_state import load_candidate, review_key, sha
from scanellome_db.registry import Entry, encode, parse, refresh_json
from test_candidate_recombination import ACC, FIRST, GENUS, KEY, QUERY, SECOND, fake_screen, process, registered
from test_edit_intake import prepare_artifact
from test_no_hit_review import QUERY as UNASSIGNED
from test_review_batch_intake import ID, REQUEST, commit
from test_review_removal import submit
from test_validation_intake import finalize, request


@pytest.mark.parametrize("monitor", [False, True])
def test_existing_species_batch_finalizes_only_the_committed_assignment(registered, tmp_path, monkeypatch, monitor):
    fake_screen(monkeypatch, "signal")
    process(registered, tmp_path, genome=True, host="Pan_troglodytes")
    data = request("review_batch", load_candidate(registered, GENUS))
    item = dict(action="release", review_id=KEY, species=SECOND)
    if monitor:
        item["monitor"] = True
    data["decisions"] = [item]
    source, output, env, name = prepare_artifact(registered, data, tmp_path, monkeypatch)
    assert name.endswith(f"/{SECOND}/{ACC}.Pt.fasta")
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env | {"GITHUB_ACTOR": "other"})
    assert not (source / name).exists()
    finalize(source, output, env, KEY, monitored=monitor)
    assert (source / name).read_text() == f">{ACC}\n{QUERY}\n"


NEW = "XY123499"
HELD = review_key(NEW, UNASSIGNED)
PROPOSED = GENUS + "-homin1"


@pytest.fixture
def mixed(registered, tmp_path, monkeypatch):
    repo = registered
    entries = parse(repo.history.read_bytes())
    entries[NEW] = Entry("review", "no_hit", False, False, "apply")
    entries[ACC] = Entry("review", "multiple_species", False, False, "apply")
    repo.history.write_bytes(encode(entries))
    refresh_json(repo.src)
    obs = [
        dict(accession=NEW, sequence=UNASSIGNED, reasons=["no_hit"], kind="orf1", origin="a" * 64, header=NEW),
        dict(accession=ACC, sequence=QUERY, reasons=["multiple_species"], kind="orf1", origin="b" * 64, header=ACC,
             recombination=dict(status="no_signal", sequence_sha256=sha(QUERY.encode()),
                                host="Homo_sapiens", species=[FIRST, SECOND])),
    ]
    _build_genus(repo, GENUS, tmp_path / "initial", requested_version="2026.1", threads=1, observations=obs)
    data = request("review_batch", load_candidate(repo, GENUS))
    data["decisions"] = [
        dict(action="release", review_id=KEY, species=SECOND),
        dict(action="release", review_id=HELD, species=f"A/{PROPOSED}/Pan_troglodytes", monitor=True),
    ]
    monkeypatch.chdir(repo.root)
    actions.git(".", "init", "-q", "--initial-branch=dev")
    parent = commit()
    REQUEST.parent.mkdir(parents=True)
    REQUEST.write_text(json.dumps(data))
    origin = commit()
    event = tmp_path / "event.json"
    event.write_text(json.dumps(dict(before=parent, after=origin)))
    output = tmp_path / "output"
    result = submit(repo, output, dict(data, actor="tester", origin=origin, run_id="123"))
    actions.prepare_producer(repo.root, output, result, base_sha=origin, origin_sha=origin,
                             run_id=123, run_attempt=1)
    source = tmp_path / "pristine"
    actions.git(".", "clone", "-q", str(repo.root), str(source))
    env = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY, GITHUB_EVENT_NAME="push",
               GITHUB_ACTOR="tester", GITHUB_EVENT_PATH=str(event), GITHUB_REF="refs/heads/dev",
               GITHUB_SHA=origin, GITHUB_RUN_ID="123")
    return source, output, env


def test_mixed_assignments_create_exactly_one_proposed_species(mixed):
    source, output, env = mixed
    table = source / actions.ICTV_TABLE
    original = table.read_bytes()
    finalize(source, output, env, KEY, monitored=False)
    review = json.loads(load_candidate(source, GENUS)["files"]["review.json"])
    assert review["monitored"][NEW]["species"] == PROPOSED
    assert review["decisions"][-1]["request_id"] == ID
    assert all(review["records"][key]["status"] == "validated" for key in [KEY, HELD])
    assert table.read_bytes() == original + f"{PROPOSED},FALSE\n".encode()
    assert (source / f"src/db_{GENUS}-A/{PROPOSED}/{NEW}.Pt.fasta").read_text() == f">{NEW}\n{UNASSIGNED}\n"
    assert (source / f"src/db_{GENUS}-B/{SECOND}/{ACC}.fasta").read_text() == f">{ACC}\n{QUERY}\n"


@pytest.mark.parametrize("tamper", ["table", "missing_table", "source", "registry"])
def test_mixed_assignments_reject_tampering_before_any_restore(mixed, tamper):
    source, output, env = mixed
    path = output / actions.PRODUCER
    manifest = json.loads(path.read_bytes())
    target = {"source": f"src/db_{GENUS}-B/{SECOND}/{ACC}.fasta", "registry": "src/accessions.tsv"}
    name = target.get(tamper, actions.ICTV_TABLE)
    change, = [item for item in manifest["changes"] if item["path"] == name]
    if tamper == "missing_table":
        manifest["changes"].remove(change)
    else:
        payload = output / "commit-files" / name
        before = payload.read_bytes()
        altered = {"table": before + b"Unrequested,FALSE\n", "source": before.replace(b"CAA", b"CTA", 1),
                   "registry": before.replace(b"manual_release", b"review_accepted", 1)}[tamper]
        assert before != altered
        payload.write_bytes(altered)
        change["sha256"] = sha(altered)
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError):
        actions.finalize_candidates(source, output, restore=True, run_context=env)
    assert actions.git(source, "status", "--porcelain") == b""
