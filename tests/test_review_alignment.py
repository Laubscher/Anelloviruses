import base64
from copy import deepcopy
from hashlib import sha256
from html import unescape
import json
import re

import pytest

from scanellome_db.candidate_pages import render_review
from scanellome_db.candidate_state import review_key, sha
from scanellome_db.github_auth import _refresh_review
from scanellome_db.review_alignment import _project, _translate, comparisons

GENUS = "Alphatorquevirus"


def example():
    seq = "ATGCTGGCTACGGCCTAACTGCCTAAGNNNT"
    digest = sha(seq.encode())
    raw = f">{digest}\n{seq}\n".encode()
    filename = f"sequences/{digest}.fasta"
    acc = "XY122001"
    key = review_key(acc, seq)
    item = dict(accession=acc, sequence_file=filename, sequence_sha256=digest,
                file_sha256=sha(raw), status="open", reasons=["terminal_qc:invalid_orf"],
                kinds=["orf1"], registry_status_at_hold="integrated")
    references = [("XY122000", "ATGCTGGCTACGGCCTATCTGCCTAAGTAA"),
                  ("XY122002", "ATGCTGGCTACGGCCTATCTGCCTAAGTAA"),
                  ("XY122003", "ATGCTGGCTACGGCCTATCTGCCTAAGTAA"),
                  ("XY122004", "ATGCTGGCTACGGCCTATCTGCCTAAGTAA")]
    refs = "".join(f">{name},GENUS={GENUS},SPECIES={GENUS}_homin1\n{dna}\n" for name,dna in references)
    files = {
        "representatives.fasta": refs.encode(),
        "review.json": json.dumps(dict(genus=GENUS, records={key:item})).encode(),
        "tree_snapshot.json": json.dumps(dict(representatives=sorted(a for a,_ in references))).encode(),
        "all_sequences.fasta": refs.encode(),
        "members.json": json.dumps({acc:dict(sequence_sha256=digest,status="review")}).encode(),
        filename: raw
    }
    state = {f"{name.split('.')[0]}_sha256":sha(data) for name,data in files.items() if not name.startswith("sequences/")}
    state.update(genus=GENUS, generation=5)
    files["state.json"] = json.dumps(state).encode()
    return dict(state=state,files=files,state_sha256=sha(files["state.json"])), (key,item)


def test_projection_preserves_insertions_and_coordinate_order():
    rows = _project("ACD", [("A--CD", "AFTCD"), ("-ACD-", "VAC-S")])
    assert rows == ["-A--CD-", "-AFTCD-", "VA--C-S"]
    assert _translate("ATGTAANNNTC") == "M*X"


def test_verified_translation_never_changes_the_review():
    bundle, item = example()
    initial = deepcopy(bundle)
    view = comparisons(GENUS, bundle, [item])[item[0]]
    assert view["checked"] == 4
    assert view["tail"] == "T" and not view["terminal"]
    assert view["rows"][0]["aligned"].replace("-", "") == "MLATA*LPKX"
    assert [r["acc"] for r in view["rows"][1:]] == ["XY122000","XY122002","XY122003"]
    assert all(r["species"]=="homin1" for r in view["rows"][1:])
    assert len({len(r["aligned"]) for r in view["rows"]}) == 1
    assert bundle == initial


@pytest.mark.parametrize("problem",["review.json","representatives.fasta","source","download","closed"])
def test_no_unverified_or_archival_alignment(problem):
    bundle, (key,row) = example()
    if problem == "download":
        row["kinds"]=["download"]
    elif problem == "closed":
        row["status"]="rejected"
    else:
        name = row["sequence_file"] if problem=="source" else problem
        bundle["files"][name] += b" "
    assert comparisons(GENUS,bundle,[(key,row)]) == {}


def test_current_and_stale_review_ui(tmp_path):
    bundle,(key,_) = example()
    html = render_review(GENUS,bundle)
    assert 'data-hold="true"' in html and 'data-remove="' + key + '"' in html
    assert 'data-kind="review"' in html
    view = json.loads(unescape(re.search('data-alignment="([^"]+)"',html)[1]))
    assert view["rows"][0]["acc"] == "XY122001" and view["tail"]=="T"
    program = html.split("<script>")[1].split("</script>")[0]
    assert key not in program and "XY122001" not in program
    assert base64.b64encode(sha256(program.encode()).digest()).decode() in html
    assert html.count("<script>") == html.count("</script>") == 1
    (tmp_path/"review.html").write_text("Old page")
    for name,data in bundle["files"].items():
        path=tmp_path/name
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(data)
    catalog={"state_sha256":bundle["state_sha256"]}
    stale = _refresh_review(tmp_path,GENUS,catalog,b"new")
    assert b'data-remove=' not in stale and b'data-alignment=' in stale
    assert _refresh_review(tmp_path,GENUS,catalog,bundle["files"]["state.json"]) == html.encode()
