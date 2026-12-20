"""Read-only context for a reviewed accession."""

from collections import defaultdict
import json
import re

from .candidate_state import sha
from .core import accession, records
from .metadata import fields
from .sample_metadata import MISSING, validate_samples


def _label(genus, name):
    return name.removeprefix(genus + "_").removeprefix(genus + "-").replace("%", "/")


def _known(value):
    return isinstance(value, str) and value.strip().casefold() not in MISSING


def _unique(values):
    found = {x for x in values if _known(x)}
    return found.pop() if len(found) == 1 else ""


def _tags(header, genus, acc):
    try:
        if not isinstance(header, str) or accession(header) != acc:
            return {}
        tags = fields(header, strict=False)
        return tags if tags.get("GENUS") == genus else {}
    except (ValueError, KeyError):
        return {}


def _verified(bundle, name):
    data = bundle["files"].get(name)
    if data and sha(data) == bundle["state"].get(name.split(".")[0] + "_sha256"):
        return data


def profiles(genus, bundle, pairs):
    from .candidate_pages import group_of

    history = bundle.get("review_history") or {}
    samples, groups, official = defaultdict(dict), defaultdict(set), defaultdict(set)
    current = {}
    wanted = {pair[0][1]["accession"] for pair in pairs}
    try:
        for version, sample in validate_samples(json.loads(_verified(bundle, "samples.json") or b"{}")).items():
            samples[accession(version)][version] = sample
    except (ValueError, TypeError):
        samples.clear()
    for filename in ("representatives.fasta", "all_sequences.fasta"):
        data = _verified(bundle, filename)
        if not data:
            continue
        try:
            for header, seq in records(data.decode()):
                acc = accession(header)
                tags = _tags(header, genus, acc)
                if tags.get("SPECIES") and tags.get("GROUP"):
                    name = _label(genus, tags["SPECIES"])
                    groups[name].add(group_of(genus, tags))
                    official[name].add(tags.get("ICTV"))
                if acc in wanted and tags:
                    current[acc, sha(seq.encode())] = tags
        except (ValueError, TypeError):
            continue
    result = {}
    for pair in pairs:
        key, row = pair[0]
        acc = row["accession"]
        headers = [h for _, item in pair for h in item.get("headers", ()) if isinstance(h, str)]
        versions = {h.split(",")[0] for h in headers if re.fullmatch(re.escape(acc) + r"\.\d+", h.split(",")[0])}
        choices = samples.get(acc, {})
        prior = history.get(acc, {})
        version = _unique(versions or choices.keys())
        if len(versions) > 1 or (choices and not version) or (version and prior.get("accession_version") != version):
            prior = {}
        sample = choices.get(version, {})
        tags = current.get((acc, row.get("sequence_sha256")))
        active = bool(tags)
        if not tags:
            records_at_hold = [_tags(h, genus, acc) for h in headers]
            tags = {k: _unique(item.get(k) for item in records_at_hold)
                    for k in ("GROUP", "SPECIES", "GENOTYPE", "HOST", "ICTV")}
        screen = row.get("recombination", {})
        check = row.get("recheck", {})
        names = [_label(genus, s) for s in screen.get("species", []) if s]
        if tags.get("SPECIES"):
            names = [_label(genus, tags["SPECIES"])]
            origin = "Candidate" if active else "At review"
        elif check.get("species"):
            names = [_label(genus, check["species"])]
            origin = "Proposed"
        else:
            origin = "Possible matches" if names else "Unassigned"
        group = group_of(genus, tags) if tags.get("GROUP") else ""
        flag = tags.get("ICTV")
        if names and all(name in groups for name in names):
            group = group or _unique(g for name in names for g in groups[name])
            if len(names) == 1:
                flag = flag or _unique(official[names[0]])
        host = tags.get("HOST")
        source = sample.get("source_host")
        if not _known(source):
            source = screen.get("host")
        info = dict(species=", ".join(names), origin=origin, group=group, genotype=tags.get("GENOTYPE"),
                    ictv=flag, host=host, source=source, reference=check.get("reference"))
        for field in ("isolate", "country", "collection_date"):
            value = sample.get(field)
            info[field] = value if _known(value) else prior.get(field)
        info = {k: v for k, v in info.items() if _known(v)}
        for field in ("host", "source"):
            if field in info:
                info[field] = info[field].replace("_", " ")
        if info.get("source", "").casefold() == info.get("host", "").casefold():
            info.pop("source", None)
        result[key] = info
    return result
