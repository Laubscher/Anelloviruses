"""Add sample descriptors to tree tips without changing candidate labels."""

from collections import defaultdict
from pathlib import Path

from ..sample_metadata import MISSING


def sample_history(metadata_repo, sample_repo=None):
    """Keep the release context, filling missing descriptors only for compatible records."""
    from ..backfill_samples import read_table

    history = read_table(metadata_repo)
    if sample_repo is None or sample_repo == metadata_repo:
        return history
    for key, current in read_table(sample_repo).items():
        if key not in history:
            history[key] = current
            continue
        prior = history[key]
        if current["accession_version"] != prior["accession_version"]:
            continue
        for field in ("isolate", "country", "collection_date"):
            if prior.get(field, "NA") == "NA" and current.get(field, "NA") != "NA":
                prior[field] = current[field]
    return history


def _tip_samples(record, samples, history):
    by_accession = defaultdict(list)
    for key in samples:
        by_accession[key.partition(".")[0]].append(key)
    pending = [record["json"]["tree"]]
    while pending:
        tip = pending.pop()
        if tip.get("children"):
            pending.extend(tip["children"])
            continue
        key, attrs = tip["name"], tip["node_attrs"]
        accession = key.partition(".")[0]
        candidates = by_accession.get(accession, [])
        version = key if "." in key or len(candidates) != 1 else candidates[0]
        sample = samples.get(version, {})
        prior = history.get(accession, {})
        if ("." in version and prior.get("accession_version") != version) or (
                "." not in key and len(candidates) > 1):
            prior = {}
        yield key, attrs, sample, prior


def mark_exemplars(record, repo):
    from ..ictv_representatives import preferences

    record.pop("exemplars", None)
    if repo is None:
        return
    approved = preferences(Path(repo), record["name"])
    if approved:
        keys = sorted(key for key, attrs, _, _ in _tip_samples(record, {}, {})
                      if key.partition(".")[0] in approved
                      and attrs.get("representative", {}).get("value") == "Representative"
                      and attrs.get("review_status", {}).get("value") not in ("no_hit", "multiple_species"))
        if keys:
            record["exemplars"] = keys


def add_isolates(record, samples, history):
    for _, attrs, sample, prior in _tip_samples(record, samples, history):
        isolate = sample.get("isolate", "NA")
        if isolate == "NA":
            isolate = prior.get("isolate", "NA")
        if isolate != "NA":
            attrs["isolate"] = {"value": isolate}
        elif "isolate" in prior or "isolate" in sample:
            attrs.pop("isolate", None)


def enrich_tree(record, samples=None, history=None, hosts=None):
    hosts = hosts or {}
    meta = record["json"]["meta"]
    annotations = record.get("proposed_metadata", {})
    known = set()
    for key, attrs, sample, prior in _tip_samples(record, samples or {}, history or {}):
        current = attrs.get("host", {}).get("value", "NA")
        attrs["host"] = {"value": hosts.get(key, current) or "NA"}
        genotype = annotations.get(key, {}).get("GENOTYPE", attrs.get("genotype", {}).get("value", ""))
        assigned = genotype.strip().casefold() not in MISSING
        if assigned or "genotype" in attrs:
            attrs["genotype"] = {"value": genotype}
        if assigned:
            known.add("genotype")
        for field in ("country", "collection_date", "source_host", "isolate"):
            value = sample.get(field, "NA")
            if field != "source_host" and value == "NA":
                value = prior.get(field, "NA")
            if field in ("country", "collection_date") or value != "NA":
                attrs[field] = {"value": value}
            else:
                attrs.pop(field, None)
            if value != "NA":
                known.add(field)
    colorings = meta.setdefault("colorings", [])
    filters = meta.setdefault("filters", [])
    for field, title in (("host", "Host"), ("country", "Country"), ("collection_date", "Collection date"),
                         ("genotype", "Genotype")):
        if field != "host" and field not in known:
            continue
        if not any(entry["key"] == field for entry in colorings):
            colorings.append(dict(key=field, title=title, type="categorical"))
        if field not in filters:
            filters.append(field)
    return record
