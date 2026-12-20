"""Check cross-genus acquisition, registry handoff and reviewed ICTV edits."""

from hashlib import sha256

import pytest

from scanellome_db.acquisition import collect, select_inputs
from scanellome_db.application import apply_additions
from scanellome_db.candidate_annotations import empty_annotations, published_compatible, validate_annotations
from scanellome_db.config import GENERA, UNCLASSIFIED
from scanellome_db.core import digest
from scanellome_db.genus_queue import destinations, replaceable
from scanellome_db.policy import CurationPolicy
from scanellome_db.registry import migrate_bytes, parse, update_bytes


def queue(repo, decisions):
    data = update_bytes(migrate_bytes(repo.root), (), (), (), decisions)
    path = repo.src / "accessions.tsv"
    path.write_bytes(data)
    return path


def test_routes_require_an_isolated_deferral(repo):
    tagged = {f"XY{i:06d}": g for i, g in enumerate(GENERA.values())}
    path = queue(repo, [(k, "deferred", "other_genus=" + g) for k, g in tagged.items()] + [
        ("ZZ000001", "deferred", "other_genus"),
        ("ZZ000002", "deferred", "other_genus+reference_review=AB000001"),
        ("ZZ000003", "excluded", "other_genus"),
        ("ZZ000004", "review", "other_genus"),
        ("ZZ000005", "deferred", "other_genus=Unknown"),
    ])
    assert destinations(parse(path.read_bytes())) == {**tagged, "ZZ000001": UNCLASSIFIED}


@pytest.mark.parametrize("request_order", [["beta", "he", "unclassified"], ["unclassified", "he", "beta"]])
def test_collect_deduplicates_and_preserves_division_checks(repo, tmp_path, request_order):
    queue(repo, [
        ("XY000001", "deferred", "other_genus"),
        ("XY000002", "deferred", "other_genus=Hetorquevirus"),
        ("XY000003", "deferred", "other_genus"),
        ("XY000004", "deferred", "reference_review=AB000001"),
        ("XY000005", "deferred", "other_genus"),
    ])

    class Client:
        def search(self, genus, term):
            hits = []
            if genus == GENERA["beta"] and "gbdiv_pat" in term:
                hits = ["XY000003.1"]
            elif "[PROP]" not in term:
                if genus == GENERA["beta"]:
                    hits = [f"XY{i:06d}.1" for i in range(1, 6)]
                elif "[ACCN]" in term:
                    hits = [f"XY{i:06d}.1" for i in (1, 2, 3) if f"XY{i:06d}[ACCN]" in term]
            return hits, dict(count=len(hits), query_translation=term)

    info = collect(repo, request_order, tmp_path / "in", client=Client(), check_only=True)
    policy = CurationPolicy.load(repo.curation)
    work, ledger = select_inputs(repo, info, policy)
    assert work == {GENERA["beta"]: [], GENERA["he"]: ["XY000002.1"], UNCLASSIFIED: ["XY000001.1"]}
    assert (UNCLASSIFIED, "XY000003.1", "excluded", "patent") in ledger
    assert set(info["genus_queue"]) == {"XY000001", "XY000002", "XY000003"}
    assert "XY000005" in policy.genus_queue
    info["genus_queue"].clear()
    with pytest.raises(ValueError, match="queue changed"):
        select_inputs(repo, info, policy)


def test_handoff_requires_a_result_and_preserves_holds(repo, tmp_path):
    key = "XY000016"
    path = queue(repo, [(key, "deferred", "other_genus=Hetorquevirus")])
    before = path.read_bytes()
    routes = {key: GENERA["he"]}
    with pytest.raises(ValueError, match="Unverified"):
        replaceable(before, routes, {}, [], [])
    with pytest.raises(ValueError, match="Unverified"):
        replaceable(before, routes, {}, [dict(accession=key, target="db_Betatorquevirus-A/sp/x.fasta")], [])
    assert path.read_bytes() == before
    out = tmp_path / "cycle"
    out.mkdir()
    apply_additions(repo.src, out, digest(path), genus_queue=routes,
                    registry_decisions=[(key, "deferred", "missing_ictv_status")])
    assert parse(path.read_bytes())[key].reason == "missing_ictv_status"
    assert key not in destinations(parse(path.read_bytes()))


def test_accept_transfer_once(repo, tmp_path):
    key = "XY000017"
    path = queue(repo, [(key, "deferred", "other_genus")])
    out = tmp_path / "cycle"
    parent = next(repo.src.glob("db_Hetorquevirus-*/*/*.fasta")).parent
    rel = parent.relative_to(repo.src) / (key + ".fasta")
    staged = out / "staging/src" / rel
    staged.parent.mkdir(parents=True)
    staged.write_text(">" + key + "\nACGT\n")
    old = digest(path)
    for _ in range(2):
        apply_additions(repo.src, out, old, genus_queue={key: UNCLASSIFIED})
        assert parse(path.read_bytes())[key].status == "integrated"
        assert (repo.src / rel).read_bytes() == staged.read_bytes()


def test_ictv_change_requires_review_and_table_agreement():
    key, seq = "MN769560", "ACGT"
    header = (key + ",GENUS=Betatorquevirus,GROUP=K,SPECIES=Betatorquevirus_homini5/22,"
              "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=")
    published, corrected = (header + "False", seq), (header + "True", seq)
    rule = dict(sequence_sha256=sha256(seq.encode()).hexdigest(), group="K",
                species="Betatorquevirus_homini5/22", previous_ictv="False", value="True")
    ledger = dict(genus=GENERA["beta"], rules={}, ictv_corrections={key: rule})
    table = {"Betatorquevirus-homini5%22": True}
    assert published_compatible(key, published, corrected, ledger, ictv=table)
    assert not published_compatible(key, published, corrected, ledger, ictv={})
    assert not published_compatible(key, published, corrected, {}, ictv=table)
    assert not published_compatible(key, published, (corrected[0], "ACGA"), ledger, ictv=table)
    assert not published_compatible(key, published, (corrected[0].replace("GROUP=K", "GROUP=L"), seq),
                                    ledger, ictv=table)


@pytest.mark.parametrize(("pair", "target"), [("9/27", "9"), ("36/38", "38")])
def test_reviewed_composite_resolution_is_accession_and_sequence_specific(pair, target):
    genus, key, seq = GENERA["beta"], "XY000001", "ACGT"
    old, new = (genus + "_homini" + suffix for suffix in (pair, target))
    header = (f"{key},GENUS={genus},GROUP=F,SPECIES={old},"
              "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True")
    published, candidate = (header, seq), (header.replace(old, new), seq)
    ledger = empty_annotations(genus)
    table = {new.replace("_", "-"): True}
    assert not published_compatible(key, published, candidate, ledger, ictv=table)
    rule = dict(sequence_sha256=sha256(seq.encode()).hexdigest(), group="F",
                previous_species=old, species=new)
    ledger["species_corrections"] = {key: rule}
    validate_annotations(genus, ledger)
    assert published_compatible(key, published, candidate, ledger, ictv=table)
    for lookup in (None, {}, {new.replace("_", "-"): False}):
        assert not published_compatible(key, published, candidate, ledger, ictv=lookup)
    for before, after in ((published, (candidate[0], "ACGA")),
                          ((header, "ACGA"), (candidate[0], "ACGA")),
                          ((header.replace(old, old + "0"), seq), candidate),
                          (published, (candidate[0].replace("GROUP=F", "GROUP=G"), seq)),
                          (published, (candidate[0].replace("Homo_sapiens", "Pan_troglodytes"), seq)),
                          ((header.replace(key, "XY000002"), seq), (candidate[0].replace(key, "XY000002"), seq))):
        assert not published_compatible(key, before, after, ledger, ictv=table)
    rule["species"] = genus + "_homini4"
    unrelated = (header.replace(old, rule["species"]), seq)
    assert not published_compatible(key, published, unrelated, ledger, ictv={genus + "-homini4": True})
    with pytest.raises(ValueError, match="species correction"):
        validate_annotations(genus, ledger)


def test_split_requires_explicit_approval_and_matching_ictv_exemplar():
    genus, key, seq = GENERA["gamma"], "XY000007", "ATGC"
    old, new = genus + "_homidi7", genus + "_homidi14"
    header = (f"{key},GENUS={genus},GROUP=B,SPECIES={old},"
              "GENOTYPE=n/a,HOST=Homo_sapiens,ICTV=True")
    before, after = (header, seq), (header.replace(old, new), seq)
    ledger = empty_annotations(genus)
    table = {tag.replace("_", "-"): True for tag in (old, new)}
    exemplars = {"XY000014": new, key: old}
    rule = dict(sequence_sha256=sha256(seq.encode()).hexdigest(), group="B",
                previous_species=old, species=new)
    ledger["species_corrections"] = {key: rule}

    def allowed(candidate=after, lookup=table, refs=exemplars):
        return published_compatible(key, before, candidate, ledger, ictv=lookup, exemplar_species=refs)

    assert not allowed()
    rule["split_exemplar"] = "XY000014"
    validate_annotations(genus, ledger)
    assert allowed()
    assert not allowed(refs={})
    assert not allowed(refs={"XY000014": old})
    assert not allowed(lookup={new.replace("_", "-"): True})
    assert not allowed(lookup={old.replace("_", "-"): True})
    assert not allowed((after[0].replace("GROUP=B", "GROUP=C"), seq))
    assert not allowed((after[0], "ATGA"))
    rule["species"] = old
    with pytest.raises(ValueError, match="species correction"):
        validate_annotations(genus, ledger)
