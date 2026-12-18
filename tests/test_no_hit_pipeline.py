import hashlib
import json
import subprocess

import pytest

from scanellome_db import candidate_actions as actions
from scanellome_db.candidate_state import load_candidate
from test_no_hit_review import ACC, GENUS, KEY, TARGET, no_hit_repo, review

TABLE = "src/lookUpTable/ICTV.csv"
REQUEST = "67348109-75fa-4cab-940b-a5aed312e06b"
FOLDER = TARGET.split("/")[1]
FILE = f"src/db_{GENUS}-A/{FOLDER}/{ACC}.fasta"


@pytest.fixture
def assignment(no_hit_repo, tmp_path):
    repo = no_hit_repo
    git = actions.git
    git(repo.root, "init", "-q", "--initial-branch=dev")
    request_file = repo.root / f".github/requests/curation/{GENUS}/{REQUEST}.json"
    request_file.parent.mkdir(parents=True)
    request_file.write_text(json.dumps(dict(schema="scanellome-candidate-curation-request-v1",
        action="release", genus=GENUS, request_id=REQUEST, review_id=KEY, species=TARGET,
        expected_state_sha256=load_candidate(repo, GENUS)["state_sha256"])))
    git(repo.root, "add", "src", "candidates", "FASTA", ".github")
    git(repo.root, "-c", "user.name=Test", "-c", "user.email=test@example.invalid", "commit", "-qm", "request")
    base = repo.revision()
    output = tmp_path / "artifact"
    cycle = review(repo, output, "release", TARGET, request_id=REQUEST, genus=GENUS)
    assert cycle["status"] == "ready" and {FILE, TABLE} <= set(cycle["changed_files"])
    actions.prepare_producer(repo.root, output, cycle, base_sha=base, origin_sha=base, run_id=9, run_attempt=1)
    source = tmp_path / "source"
    subprocess.run(["git", "clone", "-q", str(repo.root), str(source)], check=True)
    context = dict(GITHUB_RUN_ATTEMPT="1", GITHUB_REPOSITORY=actions.REPOSITORY,
                   GITHUB_EVENT_NAME="push", GITHUB_REF="refs/heads/dev", GITHUB_SHA=base, GITHUB_RUN_ID="9")
    return source, output, context


def test_persist_new_species(assignment):
    source, output, context = assignment
    original = (source / TABLE).read_bytes()
    result = actions.finalize_candidates(source, output, restore=True, run_context=context)
    committed = result["source_sha"]
    assert committed != result["base_sha"]
    assert actions.git(source, "show", committed + ":" + TABLE) == original + f"{FOLDER},FALSE\n".encode()
    assert actions.git(source, "show", committed + ":" + FILE).startswith(f">{ACC}\n".encode())
    assert not actions.allowed_path(TABLE)


@pytest.mark.parametrize("tamper", ["existing", "official", "extra", "drop", "sequence", "trigger"])
def test_reject_lookup_change_before_restore(assignment, tamper):
    source, output, context = assignment
    original = (source / TABLE).read_bytes()
    name = FILE if tamper == "sequence" else TABLE
    document = output / actions.PRODUCER
    manifest = json.loads(document.read_bytes())
    change = next(item for item in manifest["changes"] if item["path"] == name)
    path = output / "commit-files" / name
    before = path.read_bytes()
    if tamper == "trigger":
        context["GITHUB_EVENT_NAME"] = "workflow_dispatch"
    elif tamper == "drop":
        change["sha256"] = None
    else:
        raw = {"existing": before.replace(b",True", b",False", 1),
               "official": before.replace(b",FALSE", b",TRUE"),
               "extra": before + b"Other,FALSE\n", "sequence": before.replace(b"GTC", b"CTA", 1)}[tamper]
        assert raw != before
        path.write_bytes(raw)
        change["sha256"] = hashlib.sha256(raw).hexdigest()
    document.write_text(json.dumps(manifest))
    with pytest.raises(ValueError, match="ICTV|new species"):
        actions.finalize_candidates(source, output, restore=True, run_context=context)
    assert (source / TABLE).read_bytes() == original
    assert not (source / FILE).exists()
    assert actions.git(source, "status", "--porcelain") == b""
