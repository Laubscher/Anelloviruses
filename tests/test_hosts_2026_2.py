import json

import pytest

from scanellome_db.screening.hosts import Host, HostResolver


@pytest.mark.parametrize("raw, normalized, lemur", [
    ("Homo sapiens", "Homo_sapiens", False),
    ("Homo sapiens | Indri indri", "Primates", True),
    ("  hUMan | HOMO_sapiens ", "Homo_sapiens", False),
    ("Macaca mulatta", "Macaca_mulatta", False),
    ("Indri indri", "Indri_indri", True),
    ("Lemur_catta", "Lemur_catta", True),
    ("Microcebus sp.", "Microcebus_sp.", True),
    ("Daubentonia madagascariensis", "Daubentonia_madagascariensis", True),
])
def test_primate_labels(raw, normalized, lemur):
    resolved = HostResolver().resolve(raw)
    assert (resolved.kind, resolved.normalized, resolved.lemur) == ("primate", normalized, lemur)


def test_non_primate_requires_unambiguous_evidence():
    resolver = HostResolver()
    assert resolver.resolve("Sus scrofa") == Host("non_primate", False, "local_taxon", "Sus_scrofa")
    for raw in ("", "unknown", "blood", "human blood", "unknown mammal", "pig?",
                "Sus scrofa | Homo sapiens", "Sus scrofa | unknown", "pig / human"):
        assert resolver.resolve(raw).kind == "unknown"
    assert resolver.resolve("Indri indri | Sus scrofa") == Host("unknown", True, "mixed_hosts")


class Client:
    def __init__(self, name="Oryctolagus cuniculus", order="Lagomorpha"):
        self.name = name
        self.order = order
        self.calls = []
        self.search = json.dumps({"esearchresult": {"count": "1", "idlist": ["9986"]}})

    def request(self, endpoint, **params):
        self.calls.append((endpoint, params))
        assert params["db"] == "taxonomy"
        if endpoint == "esearch.fcgi":
            return self.search
        assert endpoint == "efetch.fcgi" and params["id"] == "9986"
        return f"""<TaxaSet><Taxon><TaxId>9986</TaxId>
          <ScientificName>{self.name}</ScientificName><Rank>species</Rank>
          <LineageEx><Taxon><ScientificName>Metazoa</ScientificName></Taxon>
          <Taxon><ScientificName>{self.order}</ScientificName><Rank>order</Rank></Taxon>
          </LineageEx></Taxon></TaxaSet>"""


def test_exact_remote_taxon_and_cache():
    client = Client()
    resolver = HostResolver(client)
    host = resolver.resolve("Oryctolagus cuniculus")
    assert host == Host("non_primate", False, "NCBI:txid9986", "Oryctolagus_cuniculus")
    assert resolver.resolve("Oryctolagus_cuniculus") == host
    assert len(client.calls) == 2
    assert client.calls[0][1]["term"] == '"Oryctolagus cuniculus"[sname]'
    assert HostResolver(Client("Loris tardigradus", "Primates")).resolve("Loris tardigradus").kind == "primate"


def test_conflicting_or_missing_lineage_does_not_mean_non_primate():
    for client in (Client(order=""), Client(name="Oryctolagus sp.")):
        assert HostResolver(client).resolve("Oryctolagus cuniculus").kind == "unknown"


@pytest.mark.parametrize("search", ["", "{}", '{"esearchresult":{"count":"0"}}',
                                   '{"esearchresult":{"count":"2","idlist":["1","2"]}}',
                                   '{"esearchresult":{"count":"1","idlist":"12"}}'])
def test_unavailable_or_ambiguous_taxonomy_cannot_exclude(search):
    client = Client()
    client.search = search
    assert HostResolver(client).resolve("Oryctolagus cuniculus").kind == "unknown"
    assert len(client.calls) == 1
