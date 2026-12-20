import json

import pytest

from scanellome_db.candidate_pages import render_review
from scanellome_db.candidate_state import sha
from test_review_alignment import GENUS, example


def update(bundle, **data):
    files, state = bundle["files"], bundle["state"]
    for name, value in data.items():
        filename = name + (".fasta" if isinstance(value, bytes) else ".json")
        files[filename] = value if isinstance(value, bytes) else json.dumps(value).encode()
        state[name + "_sha256"] = sha(files[filename])
    files["state.json"] = json.dumps(state).encode()
    bundle["state_sha256"] = sha(files["state.json"])


def test_representative_held_outside_tree():
    bundle, (key, row) = example()
    acc = row["accession"]
    row["reasons"] = ["candidate_tree:orf1_frame"]
    tree = json.loads(bundle["files"]["tree_snapshot.json"])
    tree["representatives"] = sorted(tree["representatives"] + [acc])
    tree["omitted_records"] = [dict(accession=acc, reason="orf1_frame")]
    sequence = bundle["files"][row["sequence_file"]].splitlines()[1]
    refs = bundle["files"]["representatives.fasta"] + b">" + acc.encode() + b"\n" + sequence + b"\n"
    update(bundle, representatives=refs, tree_snapshot=tree, review=dict(genus=GENUS, records={key: row}),
           members={acc: dict(sequence_sha256=row["sequence_sha256"], status="eligible", representative=acc)})
    page = render_review(GENUS, bundle)
    assert f'data-accept="{key}"' in page and f'data-remove="{key}"' in page
    assert 'data-rep="true"' in page and 'data-omitted="true"' in page
    assert 'class="pick ui"' not in page
    assert 'Retains the current representative. The sequence stays outside the protein tree.' in page
    assert 'id="agreeRepresentatives"' in page


@pytest.mark.parametrize("alert", [True, False])
def test_monitored_accession_is_readable_but_decisions_require_a_current_snapshot(alert):
    bundle, (key, row) = example()
    row["status"] = "validated"
    acc, digest = row["accession"], row["sequence_sha256"]
    watch = dict(review_id=key, species=GENUS + "-homin1", sequence_sha256=digest,
                 attention=alert, alternatives=["XY122000", "XY122002"] if alert else [])
    review = dict(genus=GENUS, records={key: row}, monitored={acc: watch})
    update(bundle, review=review, members={acc: dict(sequence_sha256=digest, status="eligible")})
    page = render_review(GENUS, bundle)
    assert page.count(f'data-acc="{acc}"') == 1
    assert 'data-kind="monitored"' in page and 'data-hold="true"' not in page
    assert f'data-attention="{str(alert).lower()}"' in page
    assert ('data-alternatives="XY122000, XY122002"' in page) is alert
    assert f'data-accept="{key}"' in page and 'data-withdraw="true"' in page
    assert 'data-needs_host="true"' not in page and 'data-original="' not in page
    stale = render_review(GENUS, bundle | {"state_sha256": ""})
    assert 'data-accept="' not in stale and 'data-withdraw="' not in stale
    assert 'data-alignment="' in stale
    review.pop("monitored")
    review["withdrawn"] = {acc: dict(sequence_sha256=digest)}
    update(bundle, review=review)
    page = render_review(GENUS, bundle)
    assert 'data-kind="rejected"' in page and 'Validated, then excluded' in page
    assert 'data-alignment="' not in page and 'data-accept="' not in page


def test_only_missing_host_requires_a_choice():
    bundle, (key, row) = example()
    row.update(registry_status_at_hold="review", reasons=["candidate_qc:short_n_terminus"])
    review = dict(genus=GENUS, records={key: row})
    update(bundle, review=review, members={})
    assert 'data-accept="' not in render_review(GENUS, bundle)
    bundle["review_lookup"] = {"HOST": [["Pt", "Pan_troglodytes"]]}
    page = render_review(GENUS, bundle)
    assert f'data-accept="{key}"' in page and 'data-needs_host="true"' in page
    row["headers"] = [row["accession"] + ",HOST=Pan_troglodytes"]
    update(bundle, review=review)
    page = render_review(GENUS, bundle)
    assert f'data-accept="{key}"' in page and 'data-needs_host="true"' not in page
