"""Versioned virus taxonomy. Host annotations confer no publication rights."""
import csv
from functools import lru_cache
from hashlib import sha256
from io import StringIO
import json
from pathlib import Path
from types import MappingProxyType

from .config import GENERA
from .core import accession

VERSION = "VMR_MSL41.v1.20260729"
VMR_HASH = "d40dffead926448585d40449aaac77dea67260544e331559408642956a1e8813"
CATALOGUE = frozenset(GENERA.values())


@lru_cache(maxsize=1)
def exemplars():
    """Load only the shipped snapshot. Never trust a reference from a run artifact."""
    table = Path(__file__).with_name("ictv_anelloviridae.tsv")
    raw = table.read_bytes()
    source = json.loads(table.with_suffix(".json").read_bytes())
    if (sha256(raw).hexdigest() != VMR_HASH or source.get("sha256") != VMR_HASH
            or source.get("version") != VERSION or source.get("family") != "Anelloviridae"):
        raise ValueError("Invalid Anelloviridae ICTV reference catalogue")
    rows = csv.reader(StringIO(raw.decode("utf-8")), delimiter="\t")
    if next(rows, None) != ["genus", "species", "accession", "version"]:
        raise ValueError("Invalid ICTV reference columns")
    by_id = {}
    for genus, species, key, version in rows:
        if (key != accession(key).upper() or key in by_id or version != VERSION
                or not species.startswith(genus + " ")):
            raise ValueError("Invalid or duplicate ICTV exemplar")
        by_id[key] = (genus, species)
    genera = {row[0] for row in by_id.values()}
    if not CATALOGUE <= genera or len(genera) != 37 or len(by_id) != 243:
        raise ValueError("Incomplete ICTV reference catalogue")
    return MappingProxyType(by_id)


def genera():
    return frozenset(g for g, _ in exemplars().values())


def ictv_genus(key):
    return exemplars().get(accession(key).upper(), ("", ""))[0]


def require_publishable(keys, *, observation=False):
    """Independent last check, also for versioned and legacy FASTA headers."""
    for key in keys:
        try:
            canonical = accession(key)
        except ValueError:
            # The in-memory observation ledger can describe malformed IDs.
            # They still fail strict validation at every export boundary.
            if observation:
                continue
            raise
        genus = exemplars().get(canonical.upper(), ("", ""))[0]
        if genus and genus not in CATALOGUE:
            raise ValueError(f"External ICTV exemplar cannot be published: {canonical} ({genus})")
        if "," in key:
            for field in key.split(",")[1:]:
                name, _, value = field.partition("=")
                if name == "GENUS" and value in genera() - CATALOGUE:
                    raise ValueError(f"External FASTA genus cannot be published: {value}")


def isolation_reason(key, reported, source):
    """Separate off-catalogue records before any candidate FASTA, including retries."""
    ref = ictv_genus(key)
    if ref and ref not in CATALOGUE:
        return "external_exemplar"
    if reported and reported not in CATALOGUE:
        return "external_taxonomy"
    labels = {g for g in (source, reported, ref) if g in CATALOGUE}
    if len(labels) > 1:
        return "discordant_taxonomy"
    return ""
