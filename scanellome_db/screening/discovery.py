"""Read-only, family-wide GenBank inventory for the 2026.2 preview."""

import re
from xml.etree import ElementTree

from ..core import DNA, accession
from ..genbank_orf1 import screen_annotation

QUERY = '"Anelloviridae"[Organism]'
_BATCH_SIZE = 60
_ID = re.compile(r"([A-Z][A-Z0-9_]*[0-9])(?:\.([1-9][0-9]*))?")


def _genus(record):
    # A species may be unclassified within a well-defined genus. The list of
    # genera in the primate release is deliberately not a taxonomy whitelist.
    lineage = record.findtext("GBSeq_taxonomy", "").strip().rstrip(".")
    taxa = [taxon.strip() for taxon in lineage.split(";")]
    # The terminal organism can be the family or genus itself. GenBank
    # generally omits the terminal taxon from the lineage.
    organism = record.findtext("GBSeq_organism", "").strip()
    if "Anelloviridae" not in taxa:
        if lineage and organism != "Anelloviridae":
            raise ValueError("Unexpected family in GenBank response")
        return ""
    descendants = taxa[taxa.index("Anelloviridae") + 1:]
    if not descendants:
        descendants.append(organism)
    for name in descendants:
        if re.fullmatch(r"[A-Z][a-zA-Z0-9-]*virus", name):
            return name
    return ""


def _host(record):
    hosts = {}
    for feature in record.findall(".//GBFeature"):
        if feature.findtext("GBFeature_key") != "source":
            continue
        for q in feature.findall(".//GBQualifier"):
            if q.findtext("GBQualifier_name") == "host":
                value = q.findtext("GBQualifier_value", "").strip()
                if value:
                    hosts[value] = None
    return " | ".join(hosts)


def _fetch(client, ids, include_sequence):
    xml = client.request(
        "efetch.fcgi", db="nuccore", id=",".join(ids), rettype="gb", retmode="xml"
    )
    try:
        root = ElementTree.fromstring(xml)
    except ElementTree.ParseError as exc:
        raise ValueError("Malformed GenBank XML") from exc
    if root.tag != "GBSet" or any(node.tag != "GBSeq" for node in root):
        raise ValueError("Unexpected GenBank response")
    requested = {accession(key): key for key in ids}
    rows = {}
    for record in root:
        key = record.findtext("GBSeq_accession-version", "").strip()
        match = _ID.fullmatch(key)
        if not match or not match[2]:
            raise ValueError("Missing or invalid GenBank accession.version")
        base = match[1]
        if base in rows or requested.get(base) not in {base, key}:
            raise ValueError("Duplicate, unexpected or superseded GenBank accession " + key)
        row = {
            "accession": key,
            "organism": record.findtext("GBSeq_organism", "").strip(),
            "host": _host(record),
            "genus": _genus(record),
            "source": "GenBank " + QUERY,
            "division": record.findtext("GBSeq_division", "").strip().upper(),
            "annotation": screen_annotation(record)[1],
        }
        if not row["division"]:
            raise ValueError("Missing GenBank division for " + key)
        if include_sequence:
            seq = record.findtext("GBSeq_sequence", "").strip().upper()
            # Assembly records can carry only a CONTIG descriptor.
            if seq and (not DNA.issuperset(seq) or str(len(seq)) != record.findtext("GBSeq_length")):
                raise ValueError("Invalid GenBank sequence for " + key)
            if not seq and not record.findtext("GBSeq_contig", "").strip():
                raise ValueError("Missing GenBank sequence for " + key)
            row["sequence"] = seq
        rows[base] = row
    if rows.keys() != requested.keys():
        raise ValueError("Incomplete GenBank response")
    return [rows[base] for base in requested]


def discover(client, known, *, limit=None, include_sequence=False, stats=None):
    """Yield only previously unseen accessions, one validated page at a time.

    Pass the registry plus previously handled accessions in known to resume.
    GenBank XML carries the sequence, which is omitted from output by default.
    The optional stats mapping counts hits and new accessions before limiting.
    """
    if limit is not None and (type(limit) is not int or limit < 0):
        raise ValueError("Expected a non-negative integer limit")
    existing = {accession(key).upper() for key in known}
    ids, info = client.search("Anelloviridae", term=QUERY)
    if len(ids) != info["count"] or len(set(ids)) != len(ids):
        raise ValueError("Incomplete or duplicate GenBank search results")
    pending = {}
    for key in ids:
        match = _ID.fullmatch(key)
        if not match:
            raise ValueError("Invalid GenBank search accession")
        base = match[1]
        if base in existing:
            continue
        if base in pending:
            raise ValueError("Multiple GenBank versions for " + base)
        pending[base] = key
    if stats is not None:
        stats.update(hits=len(ids), eligible=len(pending))
    wanted = sorted(pending.values())[:limit]
    for start in range(0, len(wanted), _BATCH_SIZE):
        yield from _fetch(client, wanted[start:start + _BATCH_SIZE], include_sequence)
