"""Keep verified ORF1s for manual host review without admitting them to the catalogue."""

import csv
import json

from .. import registry
from ..candidate_state import json_bytes, sha
from ..config import UNCLASSIFIED
from ..core import accession, atomic_bytes, digest
from ..mirror_catalog import CATALOGUE, ictv_genus
from ..sample_metadata import ACCESSION, parse_sample, validate_samples

PATH = "host_review.json"
HOLD = registry.Entry("review", "host_review", False, False, "family_review")


def observe(bucket, key, record, reported):
    if reported and reported not in CATALOGUE or ictv_genus(key):
        return
    from .external_panel import extract_cds
    seq, locus, why = extract_cds(record, reported)
    if not why:
        bucket[key] = dict(sequence=seq, location=locus, sample=parse_sample(record),
                           name=record.findtext("GBSeq_organism", "")[:200])


def _eligible(item):
    return (item["source_genus"] == UNCLASSIFIED and item["decision"] == "PENDING"
            and item["reason"] in ("unresolved_taxonomy", "catalogue_genus_review")
            and (item["host_class"] == "unknown" or item["reason"] == "catalogue_genus_review"))


def select(raw, folder):
    path = folder / "family_survey.tsv"
    if path.is_symlink() or digest(path) != raw["family_survey_sha256"]:
        raise ValueError("Changed host review input")
    with path.open(newline="") as stream:
        return {row["accession"]: row for row in csv.DictReader(stream, delimiter="\t") if _eligible(row)}


def save(folder, info, bucket):
    selected = select(info, folder)
    keep = {k: item for k, item in bucket.items()
            if k in selected and len(item["sequence"]) >= int(selected[k]["minimum_nt"])}
    if keep:
        raw = json_bytes(keep)
        atomic_bytes(folder / PATH, raw)
        info["host_review_sha256"] = sha(raw)


def checked(folder, info):
    from .external_panel import _translation, _interval
    path = folder / PATH
    if path.is_symlink():
        raise ValueError("Invalid host review file")
    if not path.exists() and "host_review_sha256" not in info:
        return {}
    if not path.is_file() or digest(path) != info.get("host_review_sha256"):
        raise ValueError("Changed host review file")
    selected = select(info, folder)
    items = json.loads(path.read_bytes())
    for key, row in items.items():
        start, end, _ = _interval(row["location"])
        seq = row["sequence"]
        if (not ACCESSION.fullmatch(key) or "." not in key or key not in selected or ictv_genus(key)
                or end - start != len(seq) or len(seq) < int(selected[key]["minimum_nt"])
                or set(row) != {"location", "sequence", "sample", "name"}
                or not isinstance(row["name"], str) or len(row["name"]) > 200):
            raise ValueError("Invalid host review ORF1")
        validate_samples({key: row["sample"]})
        _translation(seq)
    return items


def intake(repo, snapshot, info, ledger, sequences):
    """Attach only annotated CDS. Missing or unsupported CDS remain survey observations."""
    from ..candidate_state import observe_review
    rows = checked(snapshot, info)
    entries = registry.parse(repo.history.read_bytes())
    seen = {row["accession"] for row in ledger["records"].values()}
    samples = {}
    for version, item in rows.items():
        key = accession(version)
        if key in entries or key in seen:
            continue
        uid = observe_review(ledger, sequences, accession=key, sequence=item["sequence"],
                             header=version, kind="orf1", reasons=["host_review"],
                             origin=info["host_review_sha256"])
        ledger["records"][uid].update(genbank_name=item["name"], source_version=version)
        samples[version] = item["sample"]
        entries[key] = HOLD
    if samples:
        atomic_bytes(repo.history, registry.encode(entries))
        registry.refresh_json(repo.src)
    return samples


def remember_versions(ledger, info):
    """Search IDs can reveal a newer version even when policy prevents a new download."""
    keys = {r["accession"] for r in ledger["records"].values() if "orf1" in r["kinds"]}
    for group in info.get("searches", {}).values():
        for version in group.get("all", {}).get("ids", []):
            if "." in version and ACCESSION.fullmatch(version) and accession(version) in keys:
                known = ledger.setdefault("observed_versions", {})
                acc = accession(version)
                known[acc] = sorted({*known.get(acc, []), version})
