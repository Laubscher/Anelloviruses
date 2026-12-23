"""Project curated ORF1 records into candidate trees and cluster them without committing taxonomic changes."""

import json
import re

from .candidate_state import json_bytes, sha, tree_groups
from .config import GENERA, GROUPS
from .core import accession, records
from .curation_clusters import assign, leaders
from .genus_queue import PROJECTION_REASONS
from .metadata import ALPHA_GROUPS
from .publication import read_fasta
from .registry import parse
from .sample_metadata import _value, validate_samples


def species_totals(counts):
    """Keep provisional labels on tips and color scales, outside species totals."""
    return {key: value for key, value in counts.items()
            if key != "Unclassified" and not key.startswith("Unclassified-")}


def overlay_keys(descriptor, tips, members):
    keys = descriptor.get("curation_overlay", [])
    links = descriptor.get("curation_links", {})
    reps = set(descriptor.get("representatives", []))
    if (not isinstance(links, dict) or not all(isinstance(v, str) for v in links.values())
            or ("curation_links" in descriptor and set(links) != set(keys))
            or not set(links.values()) <= reps):
        raise ValueError("Invalid curation cluster links")
    if (not isinstance(keys, list) or not all(isinstance(k, str) for k in keys)
            or keys != sorted(set(keys)) or not set(keys).issubset(tips)
            or not set(keys).isdisjoint(members)
            or set(keys) & reps != leaders(descriptor)
            or not set(keys).isdisjoint(descriptor.get("published_representatives", []))
            or not set(keys).isdisjoint(row["accession"] for row in descriptor.get("omitted_records", []))):
        raise ValueError("Invalid candidate curation overlay")
    return set(keys)


def _read(path):
    if path.resolve() != path or path.is_symlink():
        raise ValueError("Unexpected curation symlink")
    return path.read_bytes() if path.exists() else b""


def overlay_samples(repo, tree_files, samples):
    """Project the recorded version and its corrections without editing source samples."""
    keys = set(json.loads(tree_files["tree_snapshot.json"]).get("curation_overlay", []))
    if not keys:
        return samples
    from .unclassified import local_reader
    from .unclassified_curation import state

    raw = _read(repo.root / "candidates/Unclassified/samples.json")
    source = validate_samples(json.loads(raw or b"{}"))
    manual = state(local_reader(repo.root))["records"]
    projected = {k: v for k, v in source.items() if accession(k) in keys} | (samples or {})
    curated = keys & manual.keys()
    result = {k: v for k, v in projected.items() if accession(k) not in curated}
    for key in curated:
        decision = manual[key]
        version = decision["version"]
        if accession(version) != key:
            raise ValueError("Incorrect curated sample version for " + key)
        sample = source.get(version) or projected.get(version)
        row = dict(sample or dict(source_host="NA", country="NA", collection_date="NA"))
        edits = decision["current"]["metadata"]
        for field, name in (("country", "country"), ("collection_date", "date"), ("isolate", "isolate")):
            if edits.get(name):
                row[field] = _value(field, edits[name])
        result[version] = row
    return validate_samples(result)


def apply_overlay(repo, genus, tree_files, tree_count, *, previous=None):
    from .visualization.protein import translate_preview

    if genus not in GENERA.values():
        raise ValueError("Unknown candidate genus")
    folder = repo.root / "curation/unclassified/by_genus"
    from .unclassified_curation import automatic_fasta
    automatic = automatic_fasta(repo.root, genus)
    automatic_keys = {accession(line) for line in automatic.decode("ascii").splitlines() if line.startswith(">")}
    raw = _read(folder / (genus + ".fasta")) + automatic
    descriptor = json.loads(tree_files["tree_snapshot.json"])
    if not raw.strip() and not descriptor.get("curation_overlay"):
        return tree_files, tree_count
    base = tree_files["all_sequences.fasta"]
    rows = {accession(h): (h, seq) for h, seq in records(base.decode("ascii"))}
    if tree_count != len(rows) or descriptor["sha256"] != sha(base):
        raise ValueError("Changed candidate tree input")
    for key in overlay_keys(descriptor, rows, {}):
        del rows[key]
    descriptor.pop("curation_overlay", None)
    baseline = descriptor if previous is None else previous
    protected = leaders(baseline)
    previous_links = baseline.get("curation_links", {})
    regular = set(descriptor["representatives"]) - leaders(descriptor)
    descriptor["representatives"] = sorted(regular)
    descriptor.pop("curation_links", None)
    registry = parse(repo.history.read_bytes()) if raw.strip() else {}
    held = {r["accession"] for r in descriptor.get("omitted_records", [])}
    added = []
    incoming = read_fasta(raw, genus) if raw.strip() else {}
    for key, (sequence, tags) in sorted(incoming.items()):
        entry = registry.get(key)
        # A stale manual FASTA must not provide a shortcut around automatic review checks.
        source = "apply" if key in automatic_keys else "unclassified_curation"
        if (not entry or entry.status != "review" or entry.reason not in PROJECTION_REASONS
                or entry.source != source
                or entry.in_database or entry.in_history):
            continue
        if key in rows or key in held or key in descriptor["representatives"]:
            raise ValueError("Conflicting candidate curation entry: " + key)
        group = tags["GROUP"]
        if (not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", key) or key.startswith("NODE_")
                or tags["GENOTYPE"] != "n/a" or tags["ICTV"] != "False"
                or (genus not in GROUPS and group != "n/a")
                or (genus == GENERA["alpha"] and group not in ALPHA_GROUPS.values())
                or (genus in (GENERA["beta"], GENERA["gamma"]) and not re.fullmatch("n/a|[A-Z]", group))
                or not re.fullmatch(r"n/a|[A-Za-z0-9][A-Za-z0-9_.-]*", tags["HOST"])
                or not re.fullmatch(r"Unclassified(?:-[A-Za-z0-9_.-]+)?|" + genus + r"_[A-Za-z0-9_./%-]+",
                                    tags["SPECIES"])):
            raise ValueError("Invalid candidate curation entry: " + key)
        translate_preview(sequence, key)
        header = key + "".join(f",{name}={value}" for name, value in tags.items())
        rows[key] = header, sequence
        added.append(key)
    if added:
        for other in GENERA.values():
            if other != genus:
                data = _read(folder / (other + ".fasta"))
                overlaps = set(added).intersection(accession(line) for line in data.decode("ascii").splitlines()
                                                   if line.startswith(">"))
                if overlaps:
                    raise ValueError("Multiple curation destinations: " + ", ".join(sorted(overlaps)))
        descriptor["curation_overlay"] = added
        descriptor["curation_links"] = assign(rows, added, regular, protected, previous_links=previous_links)
        descriptor["representatives"] = sorted(regular | leaders(descriptor))
        overlay_keys(descriptor, rows, {})
    data = "".join(f">{h}\n{s}\n" for h, s in rows.values()).encode("ascii")
    descriptor.update(sha256=sha(data), groups=tree_groups(rows.values()))
    return {"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(descriptor)}, len(rows)
