"""Cluster annotation persistence, conflicts and metadata-only updates."""

from copy import deepcopy
import csv
import json
from pathlib import Path
import shutil
import uuid

import pytest

from scanellome_db import candidate_annotations as annotations
from scanellome_db.candidate_cycle import candidate_cycle
from scanellome_db.candidate_state import load_candidate, sha
from scanellome_db.core import records, read_fasta, write_fasta
from scanellome_db.metadata import fields
from scanellome_db.registry import migrate_bytes

GENUS = "Hetorquevirus"


@pytest.fixture
def prepared(repo, tmp_path):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    representative, sequence = read_fasta(next(folder.glob("*.fasta")))[0]
    write_fasta(folder / "XY123456.fasta", [("XY123456", sequence)])
    result = candidate_cycle(repo, ["he"], tmp_path / "initial", refresh_only=True)
    assert result["status"] == "ready", result
    return repo, representative, sequence


def request(repo, rep, value="A2", *, bundle=None, request_id=None):
    bundle = bundle or load_candidate(repo, GENUS)
    context = annotations.annotation_context(GENUS, bundle)
    value = dict(schema=annotations.REQUEST_SCHEMA, genus=GENUS, request_id=request_id or str(uuid.uuid4()),
                 base_state_sha256=bundle["state_sha256"], edits=[dict(representative=rep, field="GENOTYPE", value=value,
                 cluster_sha256=context["clusters"][rep]["cluster_sha256"])])
    path = repo.root / annotations.REQUEST_DIRECTORY / (GENUS + ".json")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2) + "\n")
    return path, value


def genotypes(bundle):
    return {h.split(",")[0]: fields(h)["GENOTYPE"] for h, _ in records(bundle["files"]["all_sequences.fasta"].decode())}


def test_apply_annotates_exact_cluster_without_sequence_or_release_changes(prepared, tmp_path, monkeypatch):
    repo, rep, _ = prepared
    before = load_candidate(repo, GENUS)
    unchanged = {p: p.read_bytes() for p in repo.src.rglob("*.fasta")}
    unchanged.update({p: p.read_bytes() for p in repo.fasta.glob("*.fasta")})
    path, wanted = request(repo, rep)
    monkeypatch.setattr("scanellome_db.representatives.coverage", lambda *a, **k: pytest.fail("Annotation compared sequences"))
    result = annotations.apply_requests(repo, tmp_path / "annotated")
    assert result["status"] == "ready", result
    after = load_candidate(repo, GENUS)
    assert genotypes(after) == {rep: "A2", "XY123456": "A2"}
    assert after["state"]["generation"] == before["state"]["generation"] + 1
    ledger = json.loads(after["files"]["annotations.json"])
    assert ledger["requests"][wanted["request_id"]]["status"] == "applied"
    assert ledger["requests"][wanted["request_id"]]["request_sha256"] == sha(path.read_bytes())
    assert after["state"]["annotations_sha256"] == sha(after["files"]["annotations.json"])
    assert annotations.annotation_context(GENUS, after)["clusters"][rep]["values"] == genotypes(after)
    assert {p: p.read_bytes() for p in unchanged} == unchanged
    for name in ("all_sequences.fasta", "representatives.fasta"):
        assert [seq for _, seq in records(before["files"][name].decode())] == [seq for _, seq in records(after["files"][name].decode())]
    assert "candidates/Hetorquevirus/annotations.json" in result["changed_files"]
    from scanellome_db.visualization.candidate import inspect_candidate
    export = Path(result["exports"][0]["export"])
    assert inspect_candidate(repo.root, export)["ready"]


def test_repeat_request_is_noop_and_explicit_retry_can_reexport(prepared, tmp_path):
    repo, rep, _ = prepared
    request(repo, rep)
    assert annotations.apply_requests(repo, tmp_path / "first")["status"] == "ready"
    before = load_candidate(repo, GENUS)
    repeat = annotations.apply_requests(repo, tmp_path / "second")
    assert repeat["status"] == "skipped" and repeat["changed_files"] == repeat["exports"] == []
    assert load_candidate(repo, GENUS)["state_sha256"] == before["state_sha256"]
    retry = annotations.apply_requests(repo, tmp_path / "third", ["he"])
    assert retry["status"] == "ready" and retry["changed_files"] == [] and len(retry["exports"]) == 1


def test_stale_request_records_rejection_without_applying_any_edit(prepared, tmp_path):
    repo, rep, _ = prepared
    before = load_candidate(repo, GENUS)
    path, wanted = request(repo, rep)
    wanted["base_state_sha256"] = "f" * 64
    path.write_text(json.dumps(wanted))
    result = annotations.apply_requests(repo, tmp_path / "stale")
    assert result["status"] == "ready" and result["requests"][0]["status"] == "rejected"
    after = load_candidate(repo, GENUS)
    assert after["files"]["representatives.fasta"] == before["files"]["representatives.fasta"]
    assert after["files"]["all_sequences.fasta"] == before["files"]["all_sequences.fasta"]
    ledger = json.loads(after["files"]["annotations.json"])
    assert ledger["rules"] == ledger["applied"] == {}
    assert annotations.annotation_context(GENUS, after)["receipts"][wanted["request_id"]]["status"] == "rejected"


def test_cluster_checksum_and_unsupported_fields_are_rejected(prepared, tmp_path):
    repo, rep, _ = prepared
    path, wanted = request(repo, rep)
    wanted["edits"][0]["cluster_sha256"] = "f" * 64
    path.write_text(json.dumps(wanted))
    result = annotations.apply_requests(repo, tmp_path / "bad-cluster")
    assert result["requests"][0]["status"] == "rejected"
    before = load_candidate(repo, GENUS)
    path, wanted = request(repo, rep)
    wanted["edits"][0]["field"] = "HOST"
    path.write_text(json.dumps(wanted))
    assert annotations.apply_requests(repo, tmp_path / "bad-field")["status"] == "incomplete"
    assert load_candidate(repo, GENUS)["state_sha256"] == before["state_sha256"]


@pytest.mark.parametrize("value", ["A,HOST=x", " A1", "A1 ", "A\nB", "é", "x" * 65, None])
def test_genotype_cannot_inject_fasta_fields(value):
    with pytest.raises(ValueError):
        annotations.genotype(value)
    assert annotations.genotype("") == "n/a"
    assert annotations.genotype("A1.2-b") == "A1.2-b"


def test_refresh_preserves_annotation_without_recomparing_covered_records(prepared, tmp_path, monkeypatch):
    repo, rep, _ = prepared
    request(repo, rep)
    annotations.apply_requests(repo, tmp_path / "apply")
    before = load_candidate(repo, GENUS)
    import scanellome_db.representatives as reps
    original = reps.coverage
    compared = []
    def check(candidates, historical, **kwargs):
        compared.extend(candidates)
        return original(candidates, historical, **kwargs)
    monkeypatch.setattr(reps, "coverage", check)
    result = candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    assert compared == []
    after = load_candidate(repo, GENUS)
    assert genotypes(after) == genotypes(before)
    assert after["state_sha256"] == before["state_sha256"]


def test_new_covered_member_inherits_and_existing_member_is_not_recompared(prepared, tmp_path, monkeypatch):
    repo, rep, sequence = prepared
    request(repo, rep)
    annotations.apply_requests(repo, tmp_path / "apply")
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    write_fasta(folder / "XY123457.fasta", [("XY123457", sequence)])
    import scanellome_db.representatives as reps
    original = reps.coverage
    compared = []
    def check(candidates, historical, **kwargs):
        compared.extend(candidates)
        return original(candidates, historical, **kwargs)
    monkeypatch.setattr(reps, "coverage", check)
    result = candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    assert compared == ["XY123457"]
    bundle = load_candidate(repo, GENUS)
    assert genotypes(bundle) == {rep: "A2", "XY123456": "A2", "XY123457": "A2"}
    assert annotations.annotation_context(GENUS, bundle)["clusters"][rep]["count"] == 3


def test_repeated_override_retains_documented_original_value(repo, tmp_path):
    if not shutil.which("cd-hit-est"):
        pytest.skip("CD-HIT unavailable")
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    published = repo.fasta / (GENUS + "_2025.3.fasta")
    header, seq = read_fasta(published)[0]
    header = header.replace("GENOTYPE=n/a", "GENOTYPE=A1")
    write_fasta(published, [(header, seq)])
    rep = header.split(",")[0]
    (repo.root / "CSV").mkdir()
    with (repo.root / "CSV" / (GENUS + "_2025.3.csv")).open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=["GENBANK", "GENUS", "GROUP", "GENOTYPE", "HOST", "Sequence ORF1"])
        writer.writeheader()
        writer.writerow(dict(GENBANK=rep, GENUS=GENUS, GROUP="n/a", GENOTYPE="A1", HOST="Homo sapiens", **{"Sequence ORF1":seq}))
    assert candidate_cycle(repo, ["he"], tmp_path / "initial", refresh_only=True)["status"] == "ready"
    for number, value in enumerate(("A2", "A3")):
        request(repo, rep, value)
        assert annotations.apply_requests(repo, tmp_path / ("apply" + str(number)))["status"] == "ready"
    ledger = json.loads(load_candidate(repo, GENUS)["files"]["annotations.json"])
    assert ledger["applied"][rep]["previous_genotype"] == "A1"
    result = candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    assert genotypes(load_candidate(repo, GENUS))[rep] == "A3"
    assert fields(read_fasta(published)[0][0])["GENOTYPE"] == "A1"


def test_changed_representative_context_removes_inherited_label_and_reports_conflict(prepared, tmp_path):
    repo, rep, _ = prepared
    request(repo, rep)
    annotations.apply_requests(repo, tmp_path / "apply")
    bundle = load_candidate(repo, GENUS)
    ledger = annotations.ledger_for(GENUS, bundle)
    current = annotations._records(bundle["files"]["all_sequences.fasta"])
    representatives = annotations._records(bundle["files"]["representatives.fasta"])
    header, sequence = representatives[rep]
    representatives[rep] = (header.replace("hominid1", "hominid2"), sequence)
    current[rep] = representatives[rep]
    current, representatives, changed = annotations.apply_rules(GENUS, current, representatives,
        json.loads(bundle["files"]["members.json"]), ledger)
    assert fields(representatives[rep][0])["GENOTYPE"] == "n/a"
    assert fields(current["XY123456"][0])["GENOTYPE"] == "n/a"
    assert rep in changed["conflicts"] and not changed["applied"]


def test_committed_changes_remain_reported_if_tree_export_fails(prepared, tmp_path, monkeypatch):
    repo, rep, _ = prepared
    request(repo, rep)
    def broken(*args, **kwargs):
        raise OSError("export unavailable")
    monkeypatch.setattr(annotations, "export_snapshot", broken)
    result = annotations.apply_requests(repo, tmp_path / "failed-export")
    assert result["status"] == "incomplete"
    assert "candidates/Hetorquevirus/annotations.json" in result["changed_files"]
    assert "candidates/Hetorquevirus/state.json" in result["changed_files"]
    assert genotypes(load_candidate(repo, GENUS))[rep] == "A2"


def test_unmapped_member_cannot_be_implicitly_added_to_an_editable_cluster(prepared):
    repo, _, _ = prepared
    bundle = deepcopy(load_candidate(repo, GENUS))
    members = json.loads(bundle["files"]["members.json"])
    members["XY123456"]["representative"] = None
    bundle["files"]["members.json"] = annotations.json_bytes(members)
    bundle["state"]["members_sha256"] = sha(bundle["files"]["members.json"])
    bundle["files"]["state.json"] = annotations.json_bytes(bundle["state"])
    bundle["state_sha256"] = sha(bundle["files"]["state.json"])
    with pytest.raises(ValueError, match="membership"):
        annotations.annotation_context(GENUS, bundle)


def test_missing_eligible_cluster_member_disables_annotation(prepared):
    repo, rep, _ = prepared
    bundle = deepcopy(load_candidate(repo, GENUS))
    tree = annotations._records(bundle["files"]["all_sequences.fasta"])
    bundle["files"]["all_sequences.fasta"] = annotations.fasta_bytes({rep: tree[rep]})
    bundle["state"]["all_sequences_sha256"] = sha(bundle["files"]["all_sequences.fasta"])
    bundle["files"]["state.json"] = annotations.json_bytes(bundle["state"])
    bundle["state_sha256"] = sha(bundle["files"]["state.json"])
    with pytest.raises(ValueError, match="membership is absent"):
        annotations.annotation_context(GENUS, bundle)


def test_unknown_request_does_not_block_a_valid_genus(prepared, tmp_path):
    repo, rep, _ = prepared
    path, _ = request(repo, rep)
    path.with_name("Unknown.json").write_text("{}")
    result = annotations.apply_requests(repo, tmp_path / "unknown-request")
    assert result["status"] == "incomplete"
    assert genotypes(load_candidate(repo, GENUS))[rep] == "A2"
    assert any(row["genus"] == "Unknown" and row["status"] == "failed" for row in result["requests"])
    assert len(result["exports"]) == 1


def test_cluster_anchor_uses_retained_representative_variant_not_source_member_hash(repo, tmp_path):
    if not shutil.which("cd-hit-est"):
        pytest.skip("CD-HIT unavailable")
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    published = repo.fasta / (GENUS + "_2025.3.fasta")
    header, retained = read_fasta(published)[0]
    rep = header.split(",")[0]
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    source = folder / (rep + ".fasta")
    current = retained[:-3] + "CAA" + retained[-3:]
    write_fasta(source, [(rep, current)])
    write_fasta(folder / "XY123456.fasta", [("XY123456", retained)])
    assert candidate_cycle(repo, ["he"], tmp_path / "initial", refresh_only=True)["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    members = json.loads(bundle["files"]["members.json"])
    assert members[rep]["sequence_sha256"] == sha(current.encode())
    context = annotations.annotation_context(GENUS, bundle)
    assert context["clusters"][rep]["sequence_sha256"] == sha(retained.encode())
    request(repo, rep)
    assert annotations.apply_requests(repo, tmp_path / "apply")["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    assert annotations._records(bundle["files"]["representatives.fasta"])[rep][1] == retained
    assert source.read_text().splitlines()[1] == current


def test_bad_new_sequence_is_not_included_in_editable_cluster(prepared, tmp_path):
    repo, rep, seq = prepared
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    write_fasta(folder / "XY123459.fasta", [("XY123459", seq[:-1])])
    assert candidate_cycle(repo, ["he"], tmp_path / "with-hold", refresh_only=True)["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    assert annotations.annotation_context(GENUS, bundle)["clusters"][rep]["members"] == sorted([rep, "XY123456"])
    request(repo, rep)
    assert annotations.apply_requests(repo, tmp_path / "apply")["status"] == "ready"
    bundle = load_candidate(repo, GENUS)
    ledger = json.loads(bundle["files"]["annotations.json"])
    assert "XY123459" not in ledger["applied"]
    assert any(row["accession"] == "XY123459" for row in json.loads(bundle["files"]["review.json"])["records"].values())


def test_annotation_never_replaces_source_classification_or_host(prepared, tmp_path):
    repo, rep, _ = prepared
    request(repo, rep)
    annotations.apply_requests(repo, tmp_path / "apply")
    bundle = load_candidate(repo, GENUS)
    ledger = annotations.ledger_for(GENUS, bundle)
    base = annotations._records(bundle["files"]["all_sequences.fasta"])
    representatives = annotations._records(bundle["files"]["representatives.fasta"])
    members = json.loads(bundle["files"]["members.json"])
    source = dict(base)
    header, sequence = source[rep]
    source[rep] = (header.replace("Homo_sapiens", "Pan_troglodytes"), sequence)
    current, retained, _ = annotations.apply_rules(GENUS, source, representatives, members, ledger)
    assert fields(current[rep][0])["HOST"] == "Pan_troglodytes"
    assert fields(current[rep][0])["GENOTYPE"] == "A2"
    assert fields(retained[rep][0])["HOST"] == "Homo_sapiens"
    source[rep] = (header.replace("hominid1", "hominid2"), sequence)
    current, retained, result = annotations.apply_rules(GENUS, source, representatives, members, ledger)
    assert fields(current[rep][0])["SPECIES"] == GENUS + "_hominid2"
    assert fields(current[rep][0])["GENOTYPE"] == "n/a"
    assert fields(retained[rep][0])["SPECIES"] == GENUS + "_hominid1"
    assert rep in result["conflicts"]


def test_multiple_genus_requests_export_final_batch_metadata_fingerprint(prepared, tmp_path):
    from scanellome_db.visualization.candidate import inspect_candidate
    repo, rep, seq = prepared
    other = "Yodtorquevirus"
    folder = repo.src / f"db_{other}-NA/{other}-hominid1"
    write_fasta(folder / "XY223456.fasta", [("XY223456", seq)])
    assert candidate_cycle(repo, ["yod"], tmp_path / "other-initial", refresh_only=True)["status"] == "ready"
    request(repo, rep)
    bundle = load_candidate(repo, other)
    context = annotations.annotation_context(other, bundle)
    other_rep, cluster = next(iter(context["clusters"].items()))
    path = repo.root / annotations.REQUEST_DIRECTORY / (other + ".json")
    path.write_text(json.dumps(dict(schema=annotations.REQUEST_SCHEMA, genus=other, request_id=str(uuid.uuid4()),
        base_state_sha256=bundle["state_sha256"], edits=[dict(representative=other_rep, field="GENOTYPE", value="Y1", cluster_sha256=cluster["cluster_sha256"])])))
    result = annotations.apply_requests(repo, tmp_path / "batch")
    assert result["status"] == "ready" and len(result["exports"]) == 2
    for item in result["exports"]:
        report = inspect_candidate(repo.root, item["export"])
        assert report["ready"]
        assert not any(row["code"] == "stale_metadata" for row in report["warnings"])
        assert json.loads((Path(item["export"]) / "run.json").read_bytes())["metadata_sha256"] == repo.metadata_fingerprint()


def test_export_metadata_sealing_refuses_unrelated_changes(prepared, tmp_path):
    repo, rep, _ = prepared
    before = repo.metadata_fingerprint(include_annotations=False)
    source = annotations.source_fingerprint(repo.src)
    published = repo.fasta / (GENUS + "_2025.3.fasta")
    published.write_bytes(published.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="inputs changed"):
        annotations.finalize_export_metadata(repo, [], metadata_before=before, source_before=source)


def host_batch(repo, rep, updates, *, cluster=False):
    path, body = request(repo, rep)
    if not cluster:
        body["edits"].clear()
    body["edits"].extend(dict(field="HOST", accession=key, value=value) for key, value in updates)
    path.write_text(json.dumps(body))
    return path, body


@pytest.mark.parametrize("key_is_rep", [False, True])
def test_host_edit_changes_one_accession_and_survives_refresh(prepared, tmp_path, key_is_rep):
    repo, rep, sequence = prepared
    before = load_candidate(repo, GENUS)
    raw = {p: p.read_bytes() for directory in (repo.src, repo.fasta) for p in directory.rglob("*.fasta")}
    key, other = (rep, "XY123456") if key_is_rep else ("XY123456", rep)
    hosts = annotations.annotation_context(GENUS, before)["hosts"]
    assert hosts == {key: "Homo_sapiens", other: "Homo_sapiens"}
    host_batch(repo, rep, [(key, " Pan  troglodytes ")])
    result = annotations.apply_requests(repo, tmp_path / "host")
    assert result["requests"][0]["status"] == "applied", result
    after = load_candidate(repo, GENUS)
    hosts[key] = "Pan_troglodytes"
    context = annotations.annotation_context(GENUS, after)
    assert context["hosts"] == hosts and not context["host_conflicts"]
    assert genotypes(before) == genotypes(after)
    for name in ("representatives.fasta", "all_sequences.fasta"):
        expected = annotations._records(before["files"][name])
        if key in expected:
            header, seq = expected[key]
            expected[key] = (header.replace("HOST=Homo_sapiens", "HOST=Pan_troglodytes"), seq)
        assert annotations._records(after["files"][name]) == expected
    assert {p: p.read_bytes() for p in raw} == raw
    result = candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    assert load_candidate(repo, GENUS)["state_sha256"] == after["state_sha256"]
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    write_fasta(folder / "XY123457.fasta", [("XY123457", sequence)])
    result = candidate_cycle(repo, ["he"], tmp_path / "next", refresh_only=True)
    assert result["status"] == "ready", result
    assert annotations.annotation_context(GENUS, load_candidate(repo, GENUS))["hosts"] == {**hosts, "XY123457": "Homo_sapiens"}


def test_mixed_annotation_batch_preserves_both_fields_and_original_host(prepared, tmp_path):
    repo, rep, _ = prepared
    host_batch(repo, rep, [(rep, "Pan_troglodytes"), ("XY123456", "")], cluster=True)
    assert annotations.apply_requests(repo, tmp_path / "mix")["requests"][0]["status"] == "applied"
    changed = load_candidate(repo, GENUS)
    assert annotations.annotation_context(GENUS, changed)["hosts"] == {rep: "Pan_troglodytes", "XY123456": "n/a"}
    assert genotypes(changed) == {rep: "A2", "XY123456": "A2"}
    host_batch(repo, rep, [(rep, "Unknown")])
    assert annotations.apply_requests(repo, tmp_path / "again")["requests"][0]["status"] == "applied"
    result = candidate_cycle(repo, ["he"], tmp_path / "refresh", refresh_only=True)
    assert result["status"] == "ready", result
    after = load_candidate(repo, GENUS)
    assert annotations.annotation_context(GENUS, after)["hosts"] == {rep: "Unknown", "XY123456": "n/a"}
    assert annotations.ledger_for(GENUS, after)["hosts"][rep]["previous_host"] == "Homo_sapiens"
    assert genotypes(after) == genotypes(changed)


@pytest.mark.parametrize("fail", ["absent", "duplicate", "wrong-cluster", "stale"])
def test_invalid_host_batches_are_atomic(prepared, tmp_path, fail):
    repo, rep, _ = prepared
    before = load_candidate(repo, GENUS)
    path, body = host_batch(repo, rep, [(rep, "unknown")], cluster=True)
    if fail == "absent":
        body["edits"].append(dict(field="HOST", accession="XY999999", value="n/a"))
    elif fail == "duplicate":
        body["edits"].append(dict(field="HOST", accession=rep, value="n/a"))
    elif fail == "wrong-cluster":
        body["edits"].reverse()
        body["edits"][-1]["cluster_sha256"] = "0" * 64
    else:
        body["base_state_sha256"] = "0" * 64
    path.write_text(json.dumps(body))
    result = annotations.apply_requests(repo, tmp_path / fail)
    assert result["requests"][0]["status"] == ("failed" if fail == "duplicate" else "rejected")
    after = load_candidate(repo, GENUS)
    assert not annotations.ledger_for(GENUS, after).get("hosts")
    assert not annotations.ledger_for(GENUS, after)["rules"]
    for name in ("representatives.fasta", "all_sequences.fasta"):
        assert before["files"][name] == after["files"][name]


def test_host_rule_checks_individual_context_and_conflicts(prepared, tmp_path):
    repo, rep, _ = prepared
    key = "XY123456"
    host_batch(repo, rep, [(key, "Unknown")])
    before = load_candidate(repo, GENUS)
    assert annotations.apply_requests(repo, tmp_path / "apply")["requests"][0]["status"] == "applied"
    ledger = annotations.ledger_for(GENUS, load_candidate(repo, GENUS))
    current = annotations._records(before["files"]["all_sequences.fasta"])
    reps = annotations._records(before["files"]["representatives.fasta"])
    members = json.loads(before["files"]["members.json"])
    header, seq = current[key]
    for record in ((header, seq + "AAA"), (header.replace("hominid1", "hominid2"), seq),
                   (header.replace("Homo_sapiens", "Other"), seq)):
        current[key] = record
        applied, _, revision = annotations.apply_rules(GENUS, current, reps, members, ledger)
        assert applied[key] == record
        assert key in revision["host_conflicts"] and not revision["conflicts"]


def test_host_validation_and_legacy_ledgers():
    assert annotations.host("n/a") == annotations.host("   ") == "n/a"
    assert annotations.host(" Host  1-x.y ") == "Host_1-x.y"
    assert annotations.host("X" * 128) == "X" * 128
    for invalid in ("X" * 129, "host,GENOTYPE=1", "a\nb", "a\tb", "a\rb", "<script>", "é", {}, None):
        with pytest.raises(ValueError):
            annotations.host(invalid)
    ledger = annotations.empty_annotations(GENUS)
    assert annotations.validate_annotations(GENUS, deepcopy(ledger)) == ledger
    with pytest.raises(ValueError):
        annotations.validate_annotations(GENUS, dict(ledger, hosts={"XY123456": {}}, host_conflicts={}))


def test_inherit_historical_genotype_on_regular_refresh_only(repo, tmp_path, monkeypatch):
    if not shutil.which("cd-hit-est") or not shutil.which("cd-hit-est-2d"):
        pytest.skip("CD-HIT unavailable")
    repo.history.with_name("accessions.tsv").write_bytes(migrate_bytes(repo.root))
    published = repo.fasta / (GENUS + "_2025.3.fasta")
    header, seq = read_fasta(published)[0]
    rep = header.split(",")[0]
    write_fasta(published, [(header.replace("GENOTYPE=n/a", "GENOTYPE=A1"), seq)])
    original = published.read_bytes()
    folder = repo.src / f"db_{GENUS}-NA/{GENUS}-hominid1"
    write_fasta(folder / "XY123456.fasta", [("XY123456", seq)])

    def refresh(name, version):
        run = candidate_cycle(repo, ["he"], tmp_path / name, version=version, refresh_only=True)
        assert run["status"] == "ready", run
        return load_candidate(repo, GENUS)

    old = refresh("before", "2026.1")
    assert genotypes(old)["XY123456"] == "n/a"
    first = refresh("first", "2026.2")
    assert genotypes(first) == {rep: "A1", "XY123456": "A1"}
    assert first["files"]["representatives.fasta"] == old["files"]["representatives.fasta"]
    ledger = annotations.ledger_for(GENUS, first)
    assert ledger["rules"] == ledger["applied"] == {}
    assert ledger["inherited"]["XY123456"]["representative"] == rep
    compared = []
    from scanellome_db import representatives
    original_coverage = representatives.coverage

    def record(candidates, *args, **kwargs):
        compared.extend(candidates)
        return original_coverage(candidates, *args, **kwargs)

    monkeypatch.setattr(representatives, "coverage", record)
    assert refresh("repeat", "2026.2")["state_sha256"] == first["state_sha256"]
    assert compared == []
    write_fasta(folder / "XY123457.fasta", [("XY123457", seq)])
    second = refresh("new", "2026.2")
    assert compared == ["XY123457"]
    assert genotypes(second)["XY123457"] == "A1"
    request(repo, rep, "A2")
    assert annotations.apply_requests(repo, tmp_path / "manual")["status"] == "ready"
    annotated = load_candidate(repo, GENUS)
    assert set(genotypes(annotated).values()) == {"A2"}
    ledger = annotations.ledger_for(GENUS, annotated)
    assert ledger["applied"]["XY123456"]["previous_genotype"] == "n/a"
    assert not ledger["inherited"]
    assert refresh("retained", "2026.2")["state_sha256"] == annotated["state_sha256"]
    assert published.read_bytes() == original


def _genotype_cluster():
    rows, members = {}, {}
    for key, label in (("A1", "G1"), ("B1", "G2"), ("C1", "n/a"), ("X1", "n/a"), ("Y1", "G7")):
        rows[key] = (f"{key},GENUS={GENUS},GROUP=n/a,SPECIES={GENUS}_hominid1,"
                     f"GENOTYPE={label},HOST=n/a,ICTV=True", key)
        members[key] = dict(representative="A1" if key in ("X1", "Y1") else key,
                            status="eligible", sequence_sha256=sha(key.encode()))
    return rows, {k: rows[k] for k in ("A1", "B1", "C1")}, members, annotations.empty_annotations(GENUS)


def test_inherited_genotype_follows_final_link_and_never_overwrites_documented_value():
    rows, reps, members, ledger = _genotype_cluster()
    current, final, ledger = annotations.apply_rules(GENUS, rows, reps, members, ledger, inherit=True)
    assert current["Y1"] == rows["Y1"] and final == reps
    assert fields(current["X1"][0])["GENOTYPE"] == "G1"
    assert annotations.restore_genotypes(current, ledger) == rows
    for rep, expected in (("B1", "G2"), ("C1", "n/a")):
        members["X1"]["representative"] = members["Y1"]["representative"] = rep
        current, final, ledger = annotations.apply_rules(GENUS, current, final, members, ledger)
        assert fields(current["X1"][0])["GENOTYPE"] == expected
        assert current["Y1"] == rows["Y1"] and final == reps
    assert ledger["inherited"] == {}


@pytest.mark.parametrize("case", ["excluded", "review", "pending", "group", "species",
                                  "member_hash", "rep_hash", "rep_missing", "rep_in_review"])
def test_only_eligible_verified_members_inherit(case):
    rows, reps, members, ledger = _genotype_cluster()
    if case in {"excluded", "review"}:
        members["X1"]["status"] = case
    if case == "pending":
        members["X1"]["representative"] = None
    if case in {"group", "species"}:
        old, new = ("GROUP=n/a", "GROUP=X") if case == "group" else ("hominid1", "hominid2")
        rows["X1"] = (rows["X1"][0].replace(old, new), "X1")
    if case in {"member_hash", "rep_hash"}:
        members["A1" if case == "rep_hash" else "X1"]["sequence_sha256"] = "0" * 64
    if case == "rep_missing":
        del members["A1"]
    if case == "rep_in_review":
        members["A1"]["status"] = "review"
    assert annotations.apply_rules(GENUS, rows, reps, members, ledger, inherit=True) == (rows, reps, ledger)


def test_documentation_added_after_inheritance_wins_and_conflict_is_visible():
    rows, reps, members, ledger = _genotype_cluster()
    current, _, ledger = annotations.apply_rules(GENUS, rows, reps, members, ledger, inherit=True)
    rows["X1"] = current["X1"]  # The same genotype is now independently documented.
    members["X1"]["representative"] = "B1"
    ledger["rules"]["B1"] = dict(field="GENOTYPE", value="G3", **annotations._context(reps["B1"]))
    changed, _, saved = annotations.apply_rules(GENUS, rows, reps, members, ledger, fresh_source=True)
    assert changed["X1"] == rows["X1"] and "X1" not in saved["inherited"]
    assert "X1" in saved["conflicts"]["B1"]["reason"]
    reviewed, _, saved = annotations.apply_rules(GENUS, rows, reps, members, ledger, fresh_source=True,
                                                  reviewed={"B1"})
    assert fields(reviewed["X1"][0])["GENOTYPE"] == "G3"
    assert saved["applied"]["X1"]["previous_genotype"] == "G1"
