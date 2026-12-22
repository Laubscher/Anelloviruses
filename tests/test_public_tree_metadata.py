import hashlib
import json

import pytest

from scanellome_db.config import GENERA
from scanellome_db.visualization import publish, release_hosts
from test_publication_trees import REVISION, catalog, install, item, pages, tree_record


GENUS = GENERA["alpha"]
KEY = GENUS.lower()


def published(repo, version, host):
    path = repo / "FASTA" / f"{GENUS}_{version}.fasta"
    path.parent.mkdir(exist_ok=True)
    path.write_text(f">AC123456,GENUS={GENUS},HOST={host}\nATGTAA\n")
    return path.read_bytes()


def individual(repo, filename, tags="", key=None):
    directory = repo / "src" / ("db_" + GENUS + "-A") / "species"
    directory.mkdir(parents=True, exist_ok=True)
    (directory / filename).write_text(">" + (key or filename.split(".")[0]) + tags + "\nATGTAA\n")


def stored(files):
    return publish.payload(files["phylogeny/" + KEY + ".html"].decode())[KEY]


def test_refresh_preserves_tree_and_uses_its_representative_version(pages, tmp_path, monkeypatch):
    old = tree_record(GENUS, "2026.1")
    old["repVersion"] = "2025.3"
    records = install(pages, [old])
    published(tmp_path, "2025.3", "Curated_host")
    published(tmp_path, "2026.1", "Unrelated_host")
    individual(tmp_path, "AC123456.fasta", ",HOST=Individual_host")
    table = tmp_path / "config/sample_metadata.tsv"
    table.parent.mkdir()
    table.write_text("accession\taccession_version\tcollection_date\tcountry\nAC123456\tAC123456.1\t2018\tFrance\n")
    monkeypatch.setattr(publish, "build", lambda *args: pytest.fail("Unexpected rebuild"))
    _, files, errors = publish.plan(pages, catalog(records), [], REVISION, True, tmp_path)
    assert not errors
    result = stored(files)
    attrs = result["json"]["tree"]["node_attrs"]
    assert attrs["host"]["value"] == "Curated_host"
    assert attrs["collection_date"]["value"] == "2018"
    assert attrs["country"]["value"] == "France"
    assert {"host", "country", "collection_date"} <= set(result["json"]["meta"]["filters"])
    for key in ("fasta", "newick", "revision", "version", "repVersion"):
        assert result[key] == old[key]
    for key, value in old["json"]["tree"]["node_attrs"].items():
        assert attrs[key] == value


def test_individual_host_priority_and_unknown_files(tmp_path):
    table = tmp_path / "src/lookUpTable/HOST.csv"
    table.parent.mkdir(parents=True)
    table.write_text("Pt,Pan_troglodytes\n")
    individual(tmp_path, "AC123456.Pt.fasta", ",HOST=Curated_host")
    individual(tmp_path, "AC123457.Pt.fasta")
    individual(tmp_path, "AC123458.fasta")
    individual(tmp_path, "AC123459.Zz.fasta")
    individual(tmp_path, "AC123460.fasta", key="AC123461")
    keys = {f"AC{i}" for i in range(123456, 123463)}
    hosts, genotypes = release_hosts._individual_metadata(tmp_path / "src", GENUS, keys)
    assert genotypes == {}
    assert hosts == {"AC123456": "Curated_host", "AC123457": "Pan_troglodytes",
                     "AC123458": "Homo_sapiens", "AC123459": "NA"}


@pytest.mark.parametrize("variant", ["matched", "bad_hash", "other_release", "other_version", "wrong_fields"])
def test_publication_imports_only_verified_sample_fields(pages, tmp_path, monkeypatch, variant):
    records = install(pages)
    release = published(tmp_path, "2026.1", "Published_host")
    folder = tmp_path / "candidates" / GENUS
    folder.mkdir(parents=True)
    samples = {"AC123456.1": dict(source_host="Candidate_host", collection_date="Mar-2017", country="Canada", isolate="LAB 123"),
               "ZZ123456.1": dict(source_host="Candidate_host", collection_date="2025", country="Other_country")}
    if variant == "wrong_fields":
        samples["AC123456.1"]["genotype"] = "Unpublished"
    data = json.dumps(samples).encode()
    state = dict(schema="scanellome-candidate-state-v1", genus=GENUS, target_version="2026.1",
                 samples_sha256=hashlib.sha256(data).hexdigest(),
                 representatives_sha256=hashlib.sha256(release).hexdigest())
    if variant == "bad_hash":
        state["samples_sha256"] = "0" * 64
    if variant == "other_release":
        state["representatives_sha256"] = "0" * 64
    if variant == "other_version":
        state["target_version"] = "2026.2"
    (folder / "samples.json").write_bytes(data)
    (folder / "state.json").write_text(json.dumps(state))
    monkeypatch.setattr(publish, "build", lambda *args: tree_record(GENUS, "2026.1"))
    _, files, errors = publish.plan(pages, catalog(records, {GENUS: "2026.1"}), [item(GENUS, "2026.1")],
                                    REVISION, False, tmp_path)
    assert not errors
    result = stored(files)
    attrs = result["json"]["tree"]["node_attrs"]
    assert attrs["host"]["value"] == "Published_host"
    assert attrs["country"]["value"] == ("Canada" if variant == "matched" else "NA")
    assert attrs["collection_date"]["value"] == ("Mar-2017" if variant == "matched" else "NA")
    assert attrs.get("isolate") == ({"value": "LAB 123"} if variant == "matched" else None)
    assert "source_host" not in attrs
    for text in ("Candidate_host", "Other_country", "Unpublished", "ZZ123456"):
        assert text not in json.dumps(result)


def test_no_individual_file_does_not_default_to_human(tmp_path):
    record = tree_record(GENUS)
    release_hosts.enrich_public(tmp_path, record, {"AC123456": {"country": "France"}})
    attrs = record["json"]["tree"]["node_attrs"]
    assert attrs["host"]["value"] == "NA"
    assert attrs["country"]["value"] == "France"
    assert attrs["collection_date"]["value"] == "NA"


def test_publication_can_use_the_validated_release_item(pages, tmp_path, monkeypatch):
    records = install(pages)
    release = item(GENUS, "2026.1")
    release["data"] = b">AC123456,GENUS=Alphatorquevirus,HOST=Published_host\nATGTAA\n"
    release["records"]["AC123456"][1]["HOST"] = "Published_host"
    individual(tmp_path, "AC123456.fasta")
    monkeypatch.setattr(publish, "build", lambda *args: tree_record(GENUS, "2026.1"))
    _, files, errors = publish.plan(pages, catalog(records, {GENUS: "2026.1"}), [release],
                                    REVISION, False, tmp_path)
    assert not errors
    assert stored(files)["json"]["tree"]["node_attrs"]["host"]["value"] == "Published_host"


def test_public_tree_ictv_uses_release_headers_then_exact_table_matches(tmp_path):
    published(tmp_path, "2025.3", "Published_host")
    path = tmp_path / "FASTA" / f"{GENUS}_2025.3.fasta"
    path.write_text(path.read_text().replace("HOST=Published_host", "HOST=Published_host,ICTV=False"))
    table = tmp_path / "src/lookUpTable/ICTV.csv"
    table.parent.mkdir(parents=True)
    table.write_text(
        f"{GENUS}-hominid1,TRUE\n{GENUS}-hominid2,False\n"
        f"{GENUS}-hominid3,True\n{GENUS}-hominid3,FALSE\n"
        f"{GENUS}-hominid4,unknown\n{GENUS}-hominid6%7,True\n"
        "Gammatorquevirus-hominid5,True\n"
    )
    record = tree_record(GENUS)
    root = {"name": "ROOT", "node_attrs": {}, "children": [record["json"]["tree"]]}
    for number, label in enumerate(("hominid1", "hominid2", "hominid3", "hominid4", "hominid5", "hominid6/7"), 1):
        root["children"].append({"name": f"AC{123456 + number}", "node_attrs": {"species": {"value": label}}})
    record["json"]["tree"] = root
    release_hosts.enrich_public(tmp_path, record, {})
    assert [tip["node_attrs"]["ictv"]["value"] for tip in root["children"]] == [
        "False", "True", "False", "NA", "NA", "NA", "True"
    ]
    assert "ictv" not in root["node_attrs"]


def test_refresh_ictv_unavailable_stays_neutral(pages, tmp_path):
    records = install(pages, [tree_record(GENUS)])
    published(tmp_path, "2025.3", "Published_host")
    _, files, errors = publish.plan(pages, catalog(records), [], REVISION, True, tmp_path)
    assert not errors
    assert stored(files)["json"]["tree"]["node_attrs"]["ictv"] == {"value": "NA"}


def test_public_genotypes_keep_the_release_and_match_individual_headers(tmp_path):
    published(tmp_path, "2025.3", "Published_host")
    path = tmp_path / "FASTA" / f"{GENUS}_2025.3.fasta"
    path.write_text(path.read_text().replace("HOST=Published_host", "HOST=Published_host,GENOTYPE=G2"))
    individual(tmp_path, "AC123456.fasta", ",GENOTYPE=Other")
    individual(tmp_path, "AC123457.fasta", ",GENOTYPE=G3")
    individual(tmp_path, "AC123458.fasta", ",GENOTYPE=G4,GENOTYPE=G5")
    record = tree_record(GENUS)
    first = record["json"]["tree"]
    tips = [first] + [{"name": key, "node_attrs": {"species": {"value": "hominid1"}}}
                      for key in ("AC123457", "AC123458")]
    record["json"]["tree"] = {"name": "ROOT", "node_attrs": {}, "children": tips}
    for _ in range(2):
        release_hosts.enrich_public(tmp_path, record, {"AC123456": {"isolate": "Sample 2"}})
    assert [tip["node_attrs"]["genotype"]["value"] for tip in tips] == ["G2", "G3", "NA"]
    assert first["node_attrs"]["isolate"]["value"] == "Sample 2"
    assert first["node_attrs"]["host"]["value"] == "Published_host"
    assert record["json"]["tree"]["node_attrs"] == {}
    assert record["json"]["meta"]["filters"].count("genotype") == 1
    assert [c["key"] for c in record["json"]["meta"]["colorings"]].count("genotype") == 1


@pytest.mark.parametrize("variant", ["matched", "bad_hash", "other_release", "other_version", "other_species", "other_group"])
def test_public_nonrepresentative_genotype_requires_matching_snapshot(tmp_path, variant):
    release = published(tmp_path, "2025.3", "Released_host")
    folder = tmp_path / "candidates" / GENUS
    folder.mkdir(parents=True)
    sp = "hominid2" if variant == "other_species" else "hominid1"
    data = (f">AC123457,GENUS={GENUS},GROUP=1,SPECIES={GENUS}_{sp},"
            "GENOTYPE=G7,HOST=Candidate_host,ICTV=True\nATGTAA\n").encode()
    state = dict(schema="scanellome-candidate-state-v1", genus=GENUS, target_version="2025.3",
                 representatives_sha256=hashlib.sha256(release).hexdigest(),
                 all_sequences_sha256=hashlib.sha256(data).hexdigest())
    if variant == "other_release":
        state["representatives_sha256"] = "0" * 64
    if variant == "bad_hash":
        state["all_sequences_sha256"] = "0" * 64
    if variant == "other_version":
        state["target_version"] = "2026.1"
    (folder / "state.json").write_text(json.dumps(state))
    (folder / "all_sequences.fasta").write_bytes(data)
    record = tree_record(GENUS)
    group = "B" if variant == "other_group" else "A"
    tip = {"name": "AC123457", "node_attrs": {"species": {"value": "hominid1"}, "group": {"value": group}}}
    record["json"]["tree"] = {"name": "ROOT", "node_attrs": {}, "children": [record["json"]["tree"], tip]}
    release_hosts.enrich_public(tmp_path, record, {})
    assert tip["node_attrs"].get("genotype") == ({"value": "G7"} if variant == "matched" else None)
    assert "Candidate_host" not in json.dumps(record)


@pytest.mark.parametrize("previous", [None, "AC123456.1", "AC123456.2"])
def test_public_sample_labels_use_compatible_main_metadata(pages, tmp_path, monkeypatch, previous):
    records = install(pages)
    archived, current = tmp_path / "archived", tmp_path / "current"
    for repo in (archived, current):
        (repo / "config").mkdir(parents=True)
    published(archived, "2026.1", "Release_host")
    published(current, "2026.1", "New_host")
    header = "accession\taccession_version\tcollection_date\tcountry\tisolate\n"
    if previous:
        (archived / "config/sample_metadata.tsv").write_text(
            header + f"AC123456\t{previous}\tNA\tFrance\tNA\n")
    (current / "config/sample_metadata.tsv").write_text(
        header + "AC123456\tAC123456.1\t2015\tTanzania\tSample 1\n")
    monkeypatch.setattr(publish, "build", lambda *args: tree_record(GENUS, "2026.1"))
    _, files, errors = publish.plan(pages, catalog(records, {GENUS: "2026.1"}), [item(GENUS, "2026.1")],
                                    REVISION, False, archived, sample_repo=current)
    assert not errors
    attrs = stored(files)["json"]["tree"]["node_attrs"]
    assert attrs["host"]["value"] == "Release_host"
    assert attrs["country"]["value"] == ("France" if previous else "Tanzania")
    if previous == "AC123456.2":
        assert "isolate" not in attrs and attrs["collection_date"]["value"] == "NA"
    else:
        assert attrs["isolate"]["value"] == "Sample 1"
        assert attrs["collection_date"]["value"] == "2015"
