from unittest.mock import Mock

import pytest

from scanellome_db.screening.discovery import discover


def genbank(key, *, lineage="unclassified Anelloviridae", hosts=(), division="VRL",
            dna="<GBSeq_sequence>agctnr</GBSeq_sequence>"):
    values = "".join(
        f"<GBQualifier><GBQualifier_name>host</GBQualifier_name>"
        f"<GBQualifier_value>{host}</GBQualifier_value></GBQualifier>"
        for host in hosts
    )
    return f"""<GBSeq>
      <GBSeq_accession-version>{key}</GBSeq_accession-version>
      <GBSeq_organism>Unclassified virus</GBSeq_organism>
      <GBSeq_taxonomy>Viruses; Anelloviridae; {lineage}</GBSeq_taxonomy>
      <GBSeq_division>{division}</GBSeq_division>
      <GBSeq_length>6</GBSeq_length>{dna}
      <GBSeq_feature-table>
        <GBFeature>
          <GBFeature_key>source</GBFeature_key>
          <GBFeature_quals>{values}
            <GBQualifier><GBQualifier_name>isolation_source</GBQualifier_name>
              <GBQualifier_value>human sample</GBQualifier_value></GBQualifier>
          </GBFeature_quals>
        </GBFeature>
        <GBFeature>
          <GBFeature_key>CDS</GBFeature_key><GBFeature_location>&lt;1..6</GBFeature_location>
          <GBFeature_quals><GBQualifier><GBQualifier_name>gene</GBQualifier_name>
            <GBQualifier_value>ORF1</GBQualifier_value></GBQualifier></GBFeature_quals>
        </GBFeature>
      </GBSeq_feature-table>
    </GBSeq>"""


def fake(ids, *records):
    client = Mock()
    client.search.return_value = (ids, {"count": len(ids)})
    client.request.return_value = "<GBSet>" + "".join(records) + "</GBSet>"
    return client


def test_family_query_subtracts_history_before_fetch_and_preserves_raw_hosts():
    client = fake(
        ["A1.2", "A2.1", "A3.1", "A4.2", "A5.1"],
        genbank("A5.1", lineage="Betatorquevirus; unclassified Betatorquevirus",
                hosts=("human", "Sus scrofa", "human"), division="SYN"),
        genbank("A4.2", division="PAT"),
        genbank("A3.1", lineage="Chitorquevirus; Chitorquevirus indri1",
                hosts=("Indri indri",)),
    )
    known, stats = {"A1.1", "a2"}, {}
    result = list(discover(client, known, stats=stats))
    assert known == {"A1.1", "a2"}
    assert stats == {"hits": 5, "eligible": 3}
    client.search.assert_called_once_with("Anelloviridae", term='"Anelloviridae"[Organism]')
    client.request.assert_called_once_with(
        "efetch.fcgi", db="nuccore", id="A3.1,A4.2,A5.1", rettype="gb", retmode="xml"
    )
    assert [row["accession"] for row in result] == ["A3.1", "A4.2", "A5.1"]
    assert [row["genus"] for row in result] == ["Chitorquevirus", "", "Betatorquevirus"]
    assert [row["host"] for row in result] == ["Indri indri", "", "human | Sus scrofa"]
    assert [row["division"] for row in result] == ["VRL", "PAT", "SYN"]
    assert all(row["annotation"] == "partial_orf1_5prime" for row in result)
    assert all("sequence" not in row for row in result)


def test_limit_and_resume_by_base_preserve_versions_and_iupac():
    client = fake(["A3.1", "A2", "A1.3"], genbank("A2.2"))
    stats = {}
    first = list(discover(client, {"A1"}, limit=1, include_sequence=True, stats=stats))
    assert first[0]["sequence"] == "AGCTNR"
    assert first[0]["accession"] == "A2.2"
    assert stats == {"hits": 3, "eligible": 2}
    client.request.return_value = "<GBSet>" + genbank("A3.1") + "</GBSet>"
    second = list(discover(client, {"A1", first[0]["accession"]}, limit=1))
    assert [row["accession"] for row in second] == ["A3.1"]
    assert list(discover(client, {"A1", "A2", "A3"}, stats=stats)) == []
    assert stats == {"hits": 3, "eligible": 0}
    assert client.request.call_count == 2


def test_pages_are_bounded_and_checked_before_yield():
    ids = [f"X{n:03d}.1" for n in range(61)]
    client = fake(ids)
    client.request.side_effect = [
        "<GBSet>" + "".join(genbank(key) for key in ids[:60]) + "</GBSet>",
        "<GBSet/>",
    ]
    rows = discover(client, set())
    assert [next(rows)["accession"] for _ in range(60)] == ids[:60]
    assert client.request.call_count == 1
    with pytest.raises(ValueError, match="Incomplete"):
        next(rows)


@pytest.mark.parametrize("ids,count", [
    (["A1.1"], 2), (["A1.1", "A1.1"], 2), (["A1.1", "A1.2"], 2), (["bad!"], 1),
])
def test_bad_search_rejected_before_fetch(ids, count):
    client = fake(ids)
    client.search.return_value[1]["count"] = count
    with pytest.raises(ValueError):
        list(discover(client, set()))
    client.request.assert_not_called()


@pytest.mark.parametrize("bad", [
    "", genbank("A1.1"), genbank("A2.2"), genbank("A2"), genbank("B1.1"),
    genbank("A2.1", dna="<GBSeq_sequence>AAAAA</GBSeq_sequence>"),
    genbank("A2.1", dna="<GBSeq_sequence>AAAAAX</GBSeq_sequence>"),
    genbank("A2.1", division=""), genbank("A2.1", dna=""),
    genbank("A2.1").replace("Anelloviridae;", "Other;"),
    "<ERROR>Retry later</ERROR>", "<truncated>",
])
def test_failed_batch_yields_nothing(bad):
    client = fake(["A1.1", "A2.1"], genbank("A1.1"), bad)
    with pytest.raises(ValueError):
        next(discover(client, set(), include_sequence=True))


def test_contig_kept_without_sequence():
    client = fake(["A1.1"], genbank("A1.1", dna="<GBSeq_contig>join(...)</GBSeq_contig>"))
    assert next(discover(client, set(), include_sequence=True))["sequence"] == ""


def test_zero_limit_counts_only_and_negative_limit_rejected():
    client = fake(["A1.2"])
    stats = {}
    assert list(discover(client, set(), limit=0, stats=stats)) == []
    assert stats == {"hits": 1, "eligible": 1}
    with pytest.raises(ValueError):
        list(discover(client, set(), limit=-1))
    client.request.assert_not_called()


def test_taxonomy_can_omit_a_terminal_family_or_genus():
    family = genbank("A1.1").replace(
        "Viruses; Anelloviridae; unclassified Anelloviridae", "Viruses; Sanitavirales"
    ).replace("Unclassified virus", "Anelloviridae")
    genus = genbank("A2.1").replace(
        "Viruses; Anelloviridae; unclassified Anelloviridae", "Viruses; Anelloviridae"
    ).replace("Unclassified virus", "Chitorquevirus")
    records = discover(fake(["A1.1", "A2.1"], family, genus), set())
    assert [row["genus"] for row in records] == ["", "Chitorquevirus"]
