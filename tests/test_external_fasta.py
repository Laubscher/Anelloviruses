"""An external survey exports annotated coding records without admitting them."""
import csv
from hashlib import sha256
import json

import pytest

from scanellome_db.acquisition import collect, load_snapshot
from scanellome_db.config import UNCLASSIFIED
from scanellome_db.core import read_fasta
from scanellome_db.policy import CurationPolicy
from test_family_collection_2026_2 import BETA, Client, record

CDS = "ATG" + "CAA" * 498 + "TAA"


def annotated(key, genus, *, feature="ORF1", host="pig", partial=False):
    base = record(key, host, genus=genus)
    dna = "CT" + CDS + "AA"
    qualifiers = {"product": feature, "translation": "M" + "Q" * 498, "codon_start": "1"}
    values = "".join(f"<GBQualifier><GBQualifier_name>{k}</GBQualifier_name>"
                     f"<GBQualifier_value>{v}</GBQualifier_value></GBQualifier>"
                     for k, v in qualifiers.items())
    location = "&lt;3" if partial else "3"
    feature = (f"<GBFeature><GBFeature_key>CDS</GBFeature_key>"
               f"<GBFeature_location>{location}..{len(CDS)+2}</GBFeature_location>"
               "<GBFeature_intervals><GBInterval><GBInterval_from>3</GBInterval_from>"
               f"<GBInterval_to>{len(CDS)+2}</GBInterval_to>"
               f"<GBInterval_accession>{key}</GBInterval_accession></GBInterval></GBFeature_intervals>"
               f"<GBFeature_quals>{values}</GBFeature_quals></GBFeature>")
    return (base.replace("agctnr", dna).replace("<GBSeq_length>6<", f"<GBSeq_length>{len(dna)}<")
            .replace("</GBSeq_feature-table>", feature + "</GBSeq_feature-table>"))


def manifest(directory):
    with (directory / "manifest.tsv").open(newline="") as f:
        return {r["accession_version"]: r for r in csv.DictReader(f, delimiter="\t")}


def test_reuse_downloads_without_affecting_candidates(repo, tmp_path):
    rows = {
        "ABC100001.1": annotated("ABC100001.1", "Wawtorquevirus"),
        "ABC100002.2": annotated("ABC100002.2", "Gyrovirus", feature="VP1", host=None),
        "ABC100003.1": annotated("ABC100003.1", "Wawtorquevirus", partial=True),
        "ABC100004.1": annotated("ABC100004.1", "Gyrovirus", feature="VP2"),
        "ABC100005.1": annotated("ABC100005.1", "Newvirus"),
        "ABC100006.1": annotated("ABC100006.1", None),
        "ABC100007.1": annotated("ABC100007.1", "Wawtorquevirus"),
        "ABC100008.1": annotated("ABC100008.1", BETA, host="human"),
        "ABC100009.1": record("ABC100009.1", "pig", genus="Wawtorquevirus", contig=True),
        "MF187212.1": annotated("MF187212.1", "Chitorquevirus", host="Indri indri"),
        "MF541389.2": annotated("MF541389.2", "Gyrovirus", feature="VP1"),
    }
    folder = tmp_path / "input"
    before = repo.history.read_bytes()
    client = Client(rows, beta=["ABC100007.1", "ABC100008.1"])
    info = collect(repo, ["unclassified", "beta"], folder, client=client, family_survey=True)
    assert len(client.fetched) == len(set(client.fetched)) == len(rows)
    directory = folder / "external_genera"
    report = manifest(directory)
    assert set(report) == rows.keys() - {"ABC100006.1", "ABC100008.1"}
    assert info["external_genera"]["exported"] == info["external_genera"]["genera"] == 3
    assert info["external_genera"]["held"] == 6
    assert report["ABC100005.1"]["reason"] == "unknown_genus"
    assert report["ABC100007.1"]["reason"] == report["MF541389.2"]["reason"] == "discordant_taxonomy"
    assert report["ABC100009.1"]["reason"] == "missing_sequence"
    assert report["ABC100003.1"]["status"] == report["ABC100004.1"]["status"] == "held"
    assert report["MF187212.1"]["host_class"] == "primate"
    assert "primate_outside_catalogue" in (directory / "summary.tsv").read_text()
    for key, genus in (("ABC100001.1", "Wawtorquevirus"), ("ABC100002.2", "Gyrovirus"),
                       ("MF187212.1", "Chitorquevirus")):
        (header, sequence), = read_fasta(directory / f"{genus}.fasta")
        assert header.startswith(f"{key},GENUS={genus},")
        assert sequence == CDS
        assert report[key]["sha256"] == sha256(CDS.encode()).hexdigest()
    raw, work, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert not work[UNCLASSIFIED] and [k for k, _ in work[BETA]] == ["ABC100008.1"]
    assert set(raw["files"]) == {BETA, UNCLASSIFIED}
    assert not (repo.root / "candidates").exists()
    assert before == repo.history.read_bytes()


@pytest.mark.parametrize("fault", ["edited", "extra", "deleted", "link", "count", "missing_manifest"])
def test_external_replay_pins_files(repo, tmp_path, fault):
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified"], folder, family_survey=True,
                   client=Client({"AB120000.2": annotated("AB120000.2", "Etatorquevirus")}))
    path = folder / "external_genera" / "Etatorquevirus.fasta"
    if fault == "edited":
        path.write_text("changed")
    elif fault == "extra":
        (path.parent / "extra").write_text("")
    elif fault == "deleted":
        path.unlink()
    elif fault == "link":
        path.rename(tmp_path / "other")
        path.symlink_to(tmp_path / "other")
    elif fault == "count":
        info["external_genera"]["exported"] += 1
    else:
        del info["external_genera"]
    (folder / "snapshot.json").write_text(json.dumps(info))
    with pytest.raises(ValueError, match="external family survey"):
        load_snapshot(repo, folder, CurationPolicy.load(repo.curation))


def test_a_tree_suggestion_alone_cannot_label_a_fasta(repo, tmp_path, monkeypatch):
    from scanellome_db import mirror_catalog

    labels = {"A1": (BETA, ""), "G1": ("Gyrovirus", ""), "G2": ("Gyrovirus", "")}
    monkeypatch.setattr(mirror_catalog, "exemplars", lambda: labels)
    (repo.root / "config/family_taxonomy.nwk").write_text("((Q1.1,G1,G2),A1);")
    folder = tmp_path / "input"
    info = collect(repo, ["unclassified"], folder, family_survey=True,
                   client=Client({"Q1.1": annotated("Q1.1", None, feature="VP1")}))
    assert info["external_genera"]["exported"] == 0
    assert manifest(folder / "external_genera")["Q1.1"]["reason"] == "tree_only"
    assert not list((folder / "external_genera").glob("*.fasta"))
    _, work, _ = load_snapshot(repo, folder, CurationPolicy.load(repo.curation))
    assert not any(work.values())
