"""Read only specimen source and tissue attributes for verified BioSample links."""

import json
import re
from xml.etree import ElementTree

from .sample_metadata import MISSING
from .specimen import _LINKS, _label, _text

_SOURCE = {"isolation_source", "host_body_product", "sample_type"}
_TISSUE = {"host_tissue_sampled", "host_anatomical_part", "tissue_type"}
_BATCH = 30


def needs_biosample(row):
    return (len(row["biosample"]) == 1 and (not row["isolation_source"] or not row["tissue_type"])
            and bool(re.fullmatch(_LINKS["biosample"], row["biosample"][0])))


def _attributes(node):
    source, tissue = [], []
    for attribute in node.findall("Attributes/Attribute"):
        name = attribute.get("harmonized_name") or attribute.get("attribute_name", "")
        name = name.strip().lower().replace(" ", "_")
        if name not in _SOURCE and name not in _TISSUE:
            continue
        value = _text(attribute.text)
        values = source if name in _SOURCE else tissue
        if value.partition(":")[0].strip().casefold() not in MISSING and value not in values:
            values.append(value)
    return source, tissue


def _fetch(client, links):
    term = " OR ".join(f'"{link}"[Accession]' for link in links)
    data = json.loads(client.request("esearch.fcgi", db="biosample", term=term,
                                     retmode="json", retmax=len(links)))
    result = data.get("esearchresult", {}) if isinstance(data, dict) else {}
    ids = result.get("idlist") if isinstance(result, dict) else None
    if (not isinstance(ids, list) or result.get("errorlist") or result.get("ERROR")
            or str(result.get("count")) != str(len(ids)) or len(ids) > len(links)
            or not all(isinstance(k, str) and re.fullmatch(r"[1-9][0-9]*", k) for k in ids)
            or len(set(ids)) != len(ids)):
        raise ValueError("Invalid BioSample search response")
    if not ids:
        return {}
    root = ElementTree.fromstring(client.request("efetch.fcgi", db="biosample", id=",".join(ids), retmode="xml"))
    if root.tag != "BioSampleSet":
        raise ValueError("Invalid BioSample response")
    rows, seen = {}, set()
    for node in root:
        link, uid = node.get("accession"), node.get("id")
        if (node.tag != "BioSample" or node.get("access", "public") != "public"
                or link not in links or link in rows or uid not in ids or uid in seen
                or any(x.text != link for x in node.findall("Ids/Id[@db='BioSample']"))):
            raise ValueError("Unverified BioSample identity")
        seen.add(uid)
        rows[link] = _attributes(node)
    return rows


def enrich_biosamples(rows, saved, client, cache):
    """Keep original GenBank values. Unconfirmed BioSample responses never replace saved values."""
    pending = {r["biosample"][0] for r in rows.values() if needs_biosample(r)}
    missed = set()
    if client is not None:
        todo = sorted(pending - cache.keys())
        for start in range(0, len(todo), _BATCH):
            batch = todo[start:start + _BATCH]
            try:
                cache.update(_fetch(client, batch))
            except (ValueError, RuntimeError, OSError, ElementTree.ParseError):
                # A failed optional lookup must not discard the verified GenBank batch.
                pass
        missed = pending - cache.keys()

    for key, row in rows.items():
        if len(row["biosample"]) != 1:
            continue
        link = row["biosample"][0]
        previous = saved.get(key, {})
        if link in cache and needs_biosample(row):
            source, tissue = cache[link]
        elif previous.get("biosample") == [link] and "biosample_source" in previous:
            source, tissue = previous["biosample_source"], previous["biosample_tissue"]
        else:
            continue
        row.update(biosample_source=source, biosample_tissue=tissue)
        if not row["sample_type"]:
            values = row["isolation_source"] + row["tissue_type"] + source + tissue
            labels = {_label(value) for value in values}
            if len(labels) == 1:
                row["sample_type"] = labels.pop()
    return missed
