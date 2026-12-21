from hashlib import sha256

import pytest

from scanellome_db.candidate_annotations import (
    empty_annotations, published_compatible, validate_annotations,
)
from scanellome_db.config import GENERA
from scanellome_db.species_numbering import next_provisional, reserved_names


def test_reviewed_restoration_preserves_accession_sequence_status_and_series():
    genus, key, seq = GENERA["gamma"], "XY000007", "ATGC"
    old, new = genus + "_homidi30", "Unclassified-TTMDV-027B"
    header = (f"{key},GENUS={genus},GROUP=B,SPECIES={old},"
              "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=False")
    before, after = (header, seq), (header.replace(old, new), seq)
    ledger = empty_annotations(genus)
    table = {old.replace("_", "-"): False, new: False}

    def allowed(candidate=after, lookup=table):
        return published_compatible(key, before, candidate, ledger, ictv=lookup)

    assert not allowed()
    rule = dict(sequence_sha256=sha256(seq.encode()).hexdigest(), group="B",
                previous_species=old, species=new, historical_species=genus + "_homidi50")
    ledger["species_corrections"] = {key: rule}
    validate_annotations(genus, ledger)
    assert allowed()
    for bad in (None, {}, {new: False}, {old.replace("_", "-"): False}):
        assert not allowed(lookup=bad)
    for taxon in table:
        assert not allowed(lookup={**table, taxon: True})
    for field, wrong in ((key, "XY000008"), ("GROUP=B", "GROUP=C"),
                         ("ICTV=False", "ICTV=True"), ("Homo_sapiens", "Pan_troglodytes")):
        assert not allowed((after[0].replace(field, wrong), seq))
    assert not allowed((after[0], "ACTG"))
    rule["sequence_sha256"] = "0" * 64
    assert not allowed()
    rule["sequence_sha256"] = sha256(seq.encode()).hexdigest()
    for edit in (dict(historical_species=genus + "_homidi34"), dict(group="C"),
                 dict(previous_species=genus + "_homidi24"), dict(species="Unclassified-TTMDV-028B"),
                 dict(split_exemplar="XY000009")):
        ledger["species_corrections"][key] = {**rule, **edit}
        with pytest.raises(ValueError, match="species correction"):
            validate_annotations(genus, ledger)
    assert next_provisional(genus, "B", [new]) == "Unclassified-TTMDV-028B"
    assert genus + "-homidi50" in reserved_names(genus, [new])
