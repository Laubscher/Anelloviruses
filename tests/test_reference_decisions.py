"""Reference acceptance never exempts the query or another sequence version."""

import csv
from hashlib import sha256
from types import SimpleNamespace

import pytest

from scanellome_db.align import Comparator, prepare_sequence
from scanellome_db.classify import Classifier, References
from scanellome_db.config import GENERA, REFERENCE_DECISIONS
from scanellome_db.core import InvalidORF1, validate_orf1, write_fasta, write_tsv
from scanellome_db.ictv_representatives import COLUMNS as EXEMPLARS, POLICY, preferences
from scanellome_db.pipeline import reference_flags, screen
from scanellome_db.policy import CurationPolicy
from scanellome_db.reference_decisions import COLUMNS, accepted_references, parse_decisions
from scanellome_db.registry import migrate_bytes
from scanellome_db.review_edit import _check_records

GENUS, REF, QUERY = GENERA["beta"], "AC000001", "ZZ999998"
ROOT = "db_" + GENUS + "-A"
SPECIES = GENUS + "-hominid1"
SOURCE = f"{ROOT}/{SPECIES}/{REF}.fasta"
ALERT = "ambiguity_over_0.5pct"
WARNING = "ATG" + "CAR" * 10 + "CAA" * 588 + "TAA"
CLEAN = "ATG" + "CAA" * 598 + "TAA"


def configure(repo, seq=WARNING, action="prefer"):
    for path in (repo.src / SOURCE, repo.src / f"db_Group-Beta/Beta-A/{REF}.fasta"):
        write_fasta(path, [(REF, seq)])
    (repo.src / "accessions.tsv").write_bytes(migrate_bytes(repo.root))
    species = GENUS + " hominid1"
    write_tsv(repo.root / POLICY, EXEMPLARS, [(GENUS, species, REF, action, "", "manual")])
    write_tsv(repo.root / REFERENCE_DECISIONS, COLUMNS, [
        (GENUS, species, REF, SOURCE, sha256(seq.encode()).hexdigest(), ALERT, "accepted", "Reviewed ORF1")
    ])


def flags(repo, *, patent=False):
    policy = CurationPolicy.load(repo.curation)
    raw = {"genera": [GENUS], "searches": {GENUS: {
        "patent": {"ids": [REF] if patent else []}, "synthetic": {"ids": []}}}}
    return reference_flags(repo, References(repo.src, [GENUS]), raw, policy)


@pytest.mark.parametrize("action,accepted", [("prefer", True), ("exception", False), ("ordinary", False)])
def test_both_reference_roles_require_accepted_exemplar(repo, tmp_path, action, accepted):
    configure(repo, action=action)
    if action == "ordinary":
        (repo.root / POLICY).unlink()  # Species is still official.
    assert (REF in preferences(repo.root, GENUS)) == accepted
    reports = tmp_path / "reports"
    details = {}
    staged, decisions = _check_records(repo, GENUS, {QUERY: (CLEAN, "Homo_sapiens")},
                                       tmp_path / "stage", reports, 1, CurationPolicy.load(repo.curation),
                                       recheck=details)
    assert not staged and details[QUERY] == {"reference": REF, "species": SPECIES}
    assert decisions[0][-1] == ("ready_for_validation" if accepted else
                                f"reference_review={REF}+group_reference_review={REF}")
    with (reports / "reference_flags.tsv").open() as stream:
        row, = csv.DictReader(stream, delimiter="\t")
    assert row["reasons"] == ALERT and row["accession"] == REF
    assert row["blocking"] == ("" if accepted else ALERT)
    assert row["informative"] == (ALERT if accepted else "")
    assert row["justification"] == ("Reviewed ORF1" if accepted else "")


def test_reference_warning_does_not_exempt_candidate(repo, tmp_path):
    configure(repo)
    ledger = []
    policy = CurationPolicy.load(repo.curation)
    assert REF in accepted_references(repo)
    assert screen(repo, {GENUS: [(QUERY, WARNING)]}, tmp_path, ledger, 1, policy, orf1=True) == []
    assert ledger == [(GENUS, QUERY, "excluded", ALERT)]


@pytest.mark.parametrize("changed", ["deactivated", "sequence", "group", "species", "patent", "status"])
def test_changed_context_keeps_a_hold(repo, changed):
    configure(repo)
    assert REF not in flags(repo).blocking
    if changed == "deactivated":
        path = repo.root / REFERENCE_DECISIONS
        path.write_text(path.read_text().replace("accepted", "revoked"))
    elif changed == "status":
        path = repo.history
        path.write_text(path.read_text().replace(REF + "\tintegrated", REF + "\treview"))
    elif changed in {"sequence", "group"}:
        path = repo.src / (SOURCE if changed == "sequence" else f"db_Group-Beta/Beta-A/{REF}.fasta")
        write_fasta(path, [(REF, WARNING.replace("CAA", "CAG", 1))])
    elif changed == "species":
        path = repo.root / POLICY
        path.write_text(path.read_text().replace("hominid1", "hominid2"))
    if changed != "patent":
        assert not accepted_references(repo)
    result = flags(repo, patent=changed == "patent")
    assert REF in result.blocking and REF not in result.accepted


@pytest.mark.parametrize("codon", ["TAR", "TRA", "NNN", "TGR"])
def test_another_anomaly_cannot_be_accepted_even_with_matching_digest(repo, codon):
    seq = WARNING.replace("CAA", codon, 1)
    configure(repo, seq)
    assert not accepted_references(repo)
    assert REF in flags(repo).blocking
    if codon in ("TAR", "TRA"):
        for validate in (lambda s: validate_orf1(s, REF), prepare_sequence):
            with pytest.raises(InvalidORF1):
                validate(seq)
    else:
        validate_orf1(seq, REF)
        assert prepare_sequence(seq).possible_stops == 1


def test_unsupported_or_duplicate_exemptions_fail_closed(repo):
    configure(repo)
    data = (repo.root / REFERENCE_DECISIONS).read_bytes()
    for malformed in [data.replace(ALERT.encode(), b"possible_internal_stop"), data + data.splitlines(True)[1],
                      data.replace(b"Reviewed ORF1", b""), data.replace(b"db_Beta", b"../db_Beta")]:
        with pytest.raises(ValueError):
            parse_decisions(malformed)


def test_query_caches_are_not_reused_after_correction():
    refs = SimpleNamespace(by_root={"db": [("sp", REF, CLEAN)]},
                           groups={"genus": {"db": [("label", REF, CLEAN)]}})
    comparator = Comparator()
    try:
        classifier = Classifier(refs, comparator, {})
        for sequence, expected in [(CLEAN, True), ("ATG" + "GGT" * 598 + "TAA", False), (CLEAN, True)]:
            assert bool(classifier.preclassify(QUERY, sequence, "genus")) is expected
            assert bool(classifier.scan(QUERY, sequence, ["db"])) is expected
    finally:
        comparator.close()
