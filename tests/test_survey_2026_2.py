from pathlib import Path
import json

import pytest

from scanellome_db import cli, registry
from scanellome_db.core import read_fasta, write_tsv
from scanellome_db.screening import survey


def seq(n=1800, triplet="CAA"):
    return "ATG" + triplet * (n // 3 - 2) + "TAA"


def options(repo, *args):
    return cli.parser().parse_args(["survey", "--repo", str(repo.root), *map(str, args)])


def test_mixed_new_only_idempotent_and_recorded(repo, tmp_path, monkeypatch):
    pytest.importorskip("parasail")
    old = registry.encode({"AC432123": registry.Entry("history_only", "unknown", False, True, "test")})
    (repo.src / "accessions.tsv").write_bytes(old)
    target = tmp_path / "batch.tsv"
    write_tsv(target, ["accession", "host", "genus", "orf1"], [
        ["AC000000.3", "OLD", "", ""], ["AC432123.2", "OLD", "", ""],
        ["AA000001.1", "Indri indri", "Chitorquevirus", seq(1563, "GGT")],
        ["AA000002.1", "human", "", seq(1500, "GGT")],
        ["AA000003.1", "Homo sapiens", "Betatorquevirus", seq(1797)],
        ["AA000004.1", "Sus scrofa", "", seq()],
        ["AA000005.1", "Sus scrofa", "", seq(1500, "GGT")],
        ["AA000006.1", "", "", seq(1500, "GGT")],
        ["AA000007.1", "Sus scrofa", "", seq(1497)],
        ["AA000008.2", "Sus scrofa | human", "", ""],
        ["AA000009.1", "Homo sapiens", "", seq(1500)[:-6] + "TARTAA"],
    ])
    original = survey.HostResolver.resolve
    calls = []

    def resolve(self, value):
        assert value != "OLD"
        calls.append(value)
        return original(self, value)

    monkeypatch.setattr(survey.HostResolver, "resolve", resolve)
    args = options(repo, "--input", target, "--genus-identity", 75)
    result = cli.execute(args)
    out = Path(result["output"])
    assert result["counts"] == {"KEEP": 5, "OUT": 1, "PENDING": 3}
    assert len(calls) == result["processed"] == 9
    data = {r["accession"]: r for r in survey.prior_rows(out)[0]}
    assert data["AA000001"]["minimum_reason"] == "lemur"
    assert data["AA000001"]["signal"] == data["AA000002"]["signal"] == "negative"
    assert data["AA000003"]["quality"] == "short_orf1"
    assert data["AA000004"]["signal"] == "positive"
    assert data["AA000005"]["reason"] == "non_primate_no_genus_signal"
    assert data["AA000006"]["decision"] == "PENDING"
    assert data["AA000007"]["signal"] == "not_assessed"
    assert data["AA000009"]["quality"].startswith("invalid_orf1")
    assert "AA000005" in (out / "non_primates.tsv").read_text()
    assert set(registry.parse((out / "registry_out.tsv").read_bytes())) == {"AA000005"}
    assert {h for h, _ in read_fasta(out / "kept.fasta")} == {"AA000001.1", "AA000002.1", "AA000004.1"}
    assert "AA000005" not in (out / "pending.fasta").read_text()
    assert len(json.loads((out / "panel.json").read_text())["sources"]) == 12
    assert cli.execute(args)["eligible"] == 0
    assert len(calls) == 9 and repo.history.read_bytes() == old
    assert not (out / "review.tsv").exists()


def test_replay_without_host_checks_and_checksum(repo, tmp_path, monkeypatch):
    pytest.importorskip("parasail")
    target = tmp_path / "survey.tsv"
    write_tsv(target, ["accession", "host", "genus", "orf1"], [
        ["AA000001.1", "Sus scrofa", "", seq(1500, "GGT")],
        ["AA000002.1", "human", "", seq(1500, "GGT")],
    ])
    check = cli.execute(options(repo, "--input", target, "--check"))
    assert check["eligible"] == 2 and not (repo.root / "work").exists()
    args = options(repo, "--input", target, "--limit", 1)
    first = cli.execute(args)
    assert first["counts"] == {"KEEP": 0, "OUT": 0, "PENDING": 1}
    assert cli.execute(args)["counts"]["KEEP"] == 1
    assert cli.execute(args)["processed"] == 0
    monkeypatch.setattr(survey.HostResolver, "resolve", lambda *_: pytest.fail("host checked twice"))
    saved = Path(first["output"])
    replay = options(repo, "--rescore", saved, "--genus-identity", "75.5")
    assert cli.execute(replay)["counts"]["OUT"] == 1
    (saved / "pending.fasta").write_text("")
    with pytest.raises(ValueError, match="Changed survey sequences"):
        cli.execute(replay)
    (saved / "ledger.tsv").write_text("")
    with pytest.raises(ValueError, match="Changed survey ledger"):
        cli.execute(args)


def test_genbank_end_to_end_with_reverse_lemur_orf(repo):
    class Client:
        def search(self, genus, term):
            assert term == '"Anelloviridae"[Organism]'
            return ["AC000000.2", "XX000004.1"], {"count": 2}

        def request(self, endpoint, **kwargs):
            assert endpoint == "efetch.fcgi" and kwargs["id"] == "XX000004.1"
            reverse = seq(1563).translate(str.maketrans("ACGT", "TGCA"))[::-1]
            return f"""<GBSet><GBSeq><GBSeq_accession-version>XX000004.1</GBSeq_accession-version>
            <GBSeq_taxonomy>Viruses; Anelloviridae; Chitorquevirus</GBSeq_taxonomy>
            <GBSeq_length>1563</GBSeq_length><GBSeq_sequence>{reverse}</GBSeq_sequence>
            <GBSeq_division>VRL</GBSeq_division><GBFeature><GBFeature_key>source</GBFeature_key>
            <GBQualifier><GBQualifier_name>host</GBQualifier_name><GBQualifier_value>Indri indri</GBQualifier_value>
            </GBQualifier></GBFeature></GBSeq></GBSet>"""

    result = survey.run(repo, options(repo, "--genbank"), client=Client())
    assert result["eligible"] == 1 and result["hits"] == 2
    assert read_fasta(Path(result["output"]) / "kept.fasta") == [("XX000004.1", seq(1563))]


@pytest.mark.parametrize("percent", ["-3", "nan", "101", "0", "1/2"])
def test_invalid_signal_criterion(repo, percent):
    with pytest.raises(ValueError):
        cli.execute(options(repo, "--genbank", "--genus-identity", percent))


def test_only_explicit_confirmed_out_changes_registry(repo, tmp_path):
    pytest.importorskip("parasail")
    original = {"AC432123": registry.Entry("history_only", "unknown", False, True, "test")}
    (repo.src / "accessions.tsv").write_bytes(registry.encode(original))
    registry.refresh_json(repo.src)
    target = tmp_path / "survey.tsv"
    write_tsv(target, ["accession", "host", "genus", "orf1"], [
        ["AC432123.2", "Sus scrofa", "", seq(1500, "GGT")],
        ["AA000001.1", "Sus scrofa", "", seq(1500, "GGT")],
        ["AA000002.1", "human", "", seq(1500, "GGT")],
        ["AA000003.1", "", "", seq(1500, "GGT")],
        ["AA000004.1", "Sus scrofa", "", seq()],
    ])
    args = options(repo, "--input", target, "--record-out")
    with pytest.raises(ValueError, match="--genus-identity"):
        cli.execute(args)
    args.genus_identity = "75"
    assert cli.execute(args)["recorded_out"] == 1
    entries = registry.parse(repo.history.read_bytes())
    assert entries.pop("AA000001").status == "excluded"
    assert entries == original
    assert (repo.src / "accessions.json").read_bytes() == registry.json_bytes(repo.history.read_bytes())
    assert cli.execute(args)["processed"] == 0
