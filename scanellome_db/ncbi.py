"""NCBI Entrez client."""

import json
import os
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from .core import BASE_URL
from .config import GENERA, UNCLASSIFIED


def query_for(genus, *, family_survey=False):
    length = "1500:5000[SLEN]" if family_survey else "1800:5000[SLEN]"
    if genus != UNCLASSIFIED:
        return '"' + genus + '"[Organism] AND ' + length
    # These search terms cannot identify every host.
    hosts = (
        "human",
        "primate",
        "monkey",
        "ape",
        "macaque",
        "chimpanzee",
        "Homo sapiens",
        "Pan",
        "Gorilla",
        "Pongo",
        "Macaca",
        "Papio",
        "Chlorocebus",
        "Cercopithecus",
        "Colobus",
        "Mandrillus",
        "Aotus",
        "Callithrix",
        "Saguinus",
        "Saimiri",
        "Cebus",
        "Sapajus",
        "Ateles",
        "Alouatta",
        "Hylobates",
        "Nomascus",
        "Symphalangus",
        "Tarsius",
        "Lemur",
        "Microcebus",
        "Propithecus",
    )
    known = " OR ".join('"' + g + '"[Organism]' for g in GENERA.values())
    if family_survey:
        # Include taxa outside the current catalogue and records without a host label.
        return f'("Anelloviridae"[Organism] NOT ({known}))'
    host_query = " OR ".join('"' + h + '"[All Fields]' for h in hosts)
    return (
        '("Anelloviridae"[Organism] NOT ('
        + known
        + ")) AND ("
        + host_query
        + ") AND "
        + length
    )


class NCBI:
    def __init__(self, email):
        self.email = email
        self.last_request = 0.0

    def request(self, endpoint, **params):
        params.update(tool="SCANellome_Database")
        if self.email:
            params["email"] = self.email
        if os.environ.get("NCBI_API_KEY"):
            params["api_key"] = os.environ["NCBI_API_KEY"]
        url = BASE_URL + endpoint + "?" + urllib.parse.urlencode(params)
        last_error = ""
        for attempt in range(3):
            time.sleep(max(0.0, 0.4 - (time.monotonic() - self.last_request)))
            self.last_request = time.monotonic()
            try:
                req = urllib.request.Request(
                    url, headers={"User-Agent": "SCANellome-Database/1.0"}
                )
                with urllib.request.urlopen(req, timeout=45) as response:
                    return response.read().decode("utf-8")
            except urllib.error.HTTPError as exc:
                last_error = "HTTP " + str(exc.code)
                if exc.code not in {429, 500, 502, 503, 504}:
                    break
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                last_error = type(exc).__name__
            if attempt < 2:
                time.sleep(2**attempt)
        raise RuntimeError("NCBI request failed - " + last_error)

    def search(self, genus, term=None):
        term = term or query_for(genus)
        raw = self.request(
            "esearch.fcgi",
            db="nuccore",
            term=term,
            retmode="json",
            retmax=10000,
            idtype="acc",
            usehistory="y",
        )
        payload = json.loads(raw)
        result = payload.get("esearchresult", {})
        if (
            payload.get("error")
            or result.get("error")
            or result.get("ERROR")
            or result.get("errorlist")
        ):
            raise RuntimeError("NCBI rejected query for " + genus)
        warning = result.get("warninglist", {})
        if warning.get("phrasesignored") or warning.get("quotedphrasesnotfound"):
            raise RuntimeError("Unknown NCBI term for " + genus)
        total = int(result["count"])
        ids = list(result["idlist"])
        while len(ids) < total:
            page = self.request(
                "efetch.fcgi",
                db="nuccore",
                query_key=result["querykey"],
                WebEnv=result["webenv"],
                rettype="acc",
                retmode="text",
                retmax=10000,
                retstart=len(ids),
            )
            batch = [line.strip() for line in page.splitlines() if line.strip()]
            if not batch:
                raise RuntimeError("Incomplete NCBI response for " + genus)
            ids.extend(batch)
        if len(ids) != total or len(set(ids)) != total:
            raise RuntimeError("Incomplete or duplicate NCBI hits for " + genus)
        if any(
            not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]*[0-9](?:\.[0-9]+)?", x) for x in ids
        ):
            raise RuntimeError("Invalid NCBI accession in " + genus)
        return ids, {
            "query": term,
            "query_translation": result.get("querytranslation"),
            "count": total,
            "warnings": warning,
        }
