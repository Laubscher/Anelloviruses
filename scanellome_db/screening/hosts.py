"""Classify explicit /host values supplied by the new-accession inventory."""

from dataclasses import dataclass
from xml.etree import ElementTree
import json
import re


@dataclass(frozen=True)
class Host:
    kind: str = "unknown"
    lemur: bool = False
    evidence: str = "missing"
    normalized: str = ""


_LEMURS = set("""
Allocebus Avahi Cheirogaleus Daubentonia Eulemur Hapalemur Indri Lemur Lepilemur
Microcebus Mirza Phaner Prolemur Propithecus Varecia
""".split())
_PRIMATES = _LEMURS | set("""
Alouatta Aotus Ateles Callithrix Cebus Cercopithecus Chlorocebus Colobus Gorilla
Homo Hylobates Macaca Mandrillus Nomascus Pan Papio Pongo Saguinus Saimiri
Sapajus Symphalangus Tarsius
""".split())
_ALIASES = {
    "human": "Homo sapiens", "humans": "Homo sapiens",
    "homo sapiens (human)": "Homo sapiens", "human (homo sapiens)": "Homo sapiens",
    "chimpanzee": "Pan troglodytes", "macaque": "Macaca",
    "rhesus macaque": "Macaca mulatta", "aye-aye": "Daubentonia madagascariensis",
    "pig": "Sus scrofa", "domestic pig": "Sus scrofa", "swine": "Sus scrofa",
    "sus scrofa (pig)": "Sus scrofa",
}


class HostResolver:
    """Use exact names and explicit lineages. Preserve ambiguity on lookup failures."""

    def __init__(self, client=None):
        self.client = client
        self._cache = {}

    def resolve(self, host):
        values = {" ".join(v.replace("_", " ").casefold().split())
                  for v in (host or "").split("|")}
        calls = {self._one(name) for name in values}
        if len(calls) == 1:
            return calls.pop()
        if all(c.kind == "primate" for c in calls):
            return Host("primate", any(c.lemur for c in calls), "primate_hosts", "Primates")
        return Host(lemur=any(c.lemur for c in calls), evidence="mixed_hosts")

    def _one(self, key):
        if key in {"", "na", "n/a", "unknown", "not collected", "not provided", "missing"}:
            return Host()
        if key in {"primates", "primate", "monkey", "ape", "non-human primate"}:
            return Host("primate", False, "host_label", "Primates")
        if key in {"lemur", "lemurs", "lemuriformes", "chiromyiformes"}:
            return Host("primate", True, "host_label", key.capitalize())
        name = _ALIASES.get(key, key.capitalize())
        normalized = name.replace(" ", "_")
        if name in {"Sus scrofa", "Sus scrofa domesticus", "Mus musculus",
                    "Bos taurus", "Felis catus", "Canis lupus familiaris"}:
            return Host("non_primate", False, "local_taxon", normalized)
        genus = name.split()[0]
        if genus in _PRIMATES and re.fullmatch(r"[A-Z][a-z]+(?: (?:[a-z-]+|sp\.))?", name):
            return Host("primate", genus in _LEMURS, "local_genus", normalized)
        if not self.client or not re.fullmatch(r"[A-Z][a-z]+(?: [a-z-]+){1,2}", name):
            return Host(evidence="unresolved_host")
        if name not in self._cache:
            try:
                self._cache[name] = self._taxonomy(name)
            except (RuntimeError, OSError, ValueError, ElementTree.ParseError):
                self._cache[name] = Host(evidence="taxonomy_unavailable")
        return self._cache[name]

    def _taxonomy(self, name):
        raw = self.client.request("esearch.fcgi", db="taxonomy", retmode="json",
                                  term=f'"{name}"[sname]', retmax=2)
        result = json.loads(raw)
        search = result.get("esearchresult") if isinstance(result, dict) else None
        if not isinstance(search, dict):
            return Host(evidence="taxonomy_unavailable")
        ids = search.get("idlist")
        if (result.get("error") or search.get("error") or search.get("errorlist")
                or search.get("warninglist") or search.get("count") != "1"
                or not isinstance(ids, list) or len(ids) != 1
                or not re.fullmatch(r"[1-9][0-9]*", str(ids[0]))):
            return Host(evidence="taxonomy_unresolved")
        taxid = str(ids[0])
        xml = self.client.request("efetch.fcgi", db="taxonomy", id=taxid, retmode="xml")
        tree = ElementTree.fromstring(xml)
        if tree.tag != "TaxaSet" or len(tree) != 1 or tree[0].tag != "Taxon":
            return Host(evidence="taxonomy_unresolved")
        taxon = tree[0]
        if (taxon.findtext("TaxId") != taxid or taxon.findtext("ScientificName") != name
                or taxon.findtext("Rank") not in {"species", "subspecies"}):
            return Host(evidence="taxonomy_mismatch")
        lineage = {p.findtext("ScientificName") for p in taxon.findall("LineageEx/Taxon")}
        orders = {p.findtext("ScientificName") for p in taxon.findall("LineageEx/Taxon")
                  if p.findtext("Rank") == "order"}
        if "Metazoa" not in lineage or len(orders) != 1 or not all(orders):
            return Host(evidence="taxonomy_incomplete")
        lemur = bool(lineage & {"Lemuriformes", "Chiromyiformes"})
        if ("Primates" in lineage or lemur) and orders != {"Primates"}:
            return Host(evidence="taxonomy_inconsistent")
        kind = "primate" if "Primates" in orders else "non_primate"
        return Host(kind, lemur, "NCBI:txid" + taxid, name.replace(" ", "_"))
