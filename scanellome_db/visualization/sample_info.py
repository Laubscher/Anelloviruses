"""Add sample descriptors to tree tips without changing candidate labels."""

from collections import defaultdict


def enrich_tree(record, samples=None, history=None, hosts=None):
    samples, history, hosts = samples or {}, history or {}, hosts or {}
    by_accession = defaultdict(list)
    for key in samples:
        by_accession[key.partition(".")[0]].append(key)
    dataset = record["json"]
    meta = dataset["meta"]
    known = set()
    pending = [dataset["tree"]]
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
        current = attrs.get("host", {}).get("value", "NA")
        attrs["host"] = {"value": hosts.get(key, current) or "NA"}
        for field in ("country", "collection_date", "source_host"):
            value = sample.get(field, "NA")
            if field != "source_host" and value == "NA":
                value = prior.get(field, "NA")
            if field != "source_host" or value != "NA":
                attrs[field] = {"value": value}
            else:
                attrs.pop(field, None)
            if value != "NA":
                known.add(field)
    colorings = meta.setdefault("colorings", [])
    filters = meta.setdefault("filters", [])
    for field, title in (("host", "Host"), ("country", "Country"), ("collection_date", "Collection date")):
        if field != "host" and field not in known:
            continue
        if not any(entry["key"] == field for entry in colorings):
            colorings.append(dict(key=field, title=title, type="categorical"))
        if field not in filters:
            filters.append(field)
    return record
