"""Track alternatives for a validated record using candidate membership metadata."""

from collections import defaultdict
from io import BytesIO
import json

from .core import accession
from .metadata import fields, species_name


def _mapping(data):
    return data if isinstance(data, dict) else json.loads(data)


def register_monitor(review, key, species, files):
    row = review["records"][key]
    acc = row["accession"]
    previous = _mapping(files["members.json"]).get(acc)
    if (row["status"] != "validated" or "orf1" not in row["kinds"]
            or not species.startswith(review["genus"] + "-") or acc in review.get("withdrawn", {})
            or previous and (previous["status"] == "excluded"
                             or previous["sequence_sha256"] != row["sequence_sha256"])):
        raise ValueError("Choose a current validated record to monitor")
    review.setdefault("monitored", {})[acc] = dict(
        review_id=key, species=species, sequence_sha256=row["sequence_sha256"],
        attention=False, alternatives=[],
    )


def clear_monitor(review, acc):
    watches = review.get("monitored")
    if watches is not None:
        watches.pop(acc, None)
        if not watches:
            del review["monitored"]


def _headers(data):
    for line in BytesIO(data):
        if line.startswith(b">"):
            header = line[1:].decode().strip()
            yield accession(header), header


def _eligible(files, genus, species, review):
    members = _mapping(files["members.json"])
    held = set(review.get("withdrawn", {}))
    held.update(row["accession"] for row in review.get("records", {}).values() if row["status"] == "open")
    held.update(acc for acc, history in review.get("start_revisions", {}).items()
                if history and history[-1]["status"] != "accepted")
    grouped = defaultdict(dict)
    omitted = set(review.get("monitored", {})) - held
    for acc, header in _headers(files["all_sequences.fasta"]):
        omitted.discard(acc)
        item = members.get(acc)
        if not item or item["status"] != "eligible" or acc in held:
            continue
        tags = fields(header)
        if tags["GENUS"] == genus and tags["SPECIES"] in species:
            grouped[tags["SPECIES"]][acc] = item
    if omitted:
        for acc, header in _headers(files.get("representatives.fasta", b"")):
            if acc not in omitted:
                continue
            watch = review["monitored"][acc]
            item = members.get(acc, {})
            tags = fields(header)
            if (item.get("status") == "eligible" and item.get("representative") == acc
                    and item.get("sequence_sha256") == watch["sequence_sha256"]
                    and tags["GENUS"] == genus and tags["SPECIES"] == species_name(genus, watch["species"])):
                grouped[tags["SPECIES"]][acc] = item
    return grouped


def _alternatives(acc, watch, current, previous, excluded, prior_excluded):
    prior = {item["sequence_sha256"] for key, item in previous.items()
             if key not in prior_excluded and not item.get("pending_representative")}
    pending = set(watch["alternatives"])
    leader = current[acc].get("representative")

    def rank(key):
        other = current[key].get("representative")
        return (not leader or other != leader, other != key, key)

    seen = {watch["sequence_sha256"]}
    result = []
    for key in sorted(current.keys() - excluded, key=rank):
        digest = current[key]["sequence_sha256"]
        if current[key].get("pending_representative") or digest in seen or (key not in pending and digest in prior):
            continue
        result.append(key)
        seen.add(digest)
    return result


def update_monitors(review, files, *, baseline=(), previous=None):
    watches = review.get("monitored")
    if not watches:
        return
    genus = review["genus"]
    species = {acc: species_name(genus, item["species"]) for acc, item in watches.items()}
    now = _eligible(files, genus, set(species.values()), review)
    old_review = _mapping(previous.get("review.json", {})) if previous else review
    old = _eligible(previous, genus, set(species.values()), old_review) if previous else now
    for acc, label in species.items():
        watch = watches[acc]
        original = review["records"].get(watch["review_id"], {})
        if (original.get("status") != "validated" or original.get("accession") != acc
                or watch["sequence_sha256"] != original.get("sequence_sha256")
                or now[label].get(acc, {}).get("sequence_sha256") != watch["sequence_sha256"]):
            clear_monitor(review, acc)
    for acc, watch in watches.items():
        label = species[acc]
        peers = [] if acc in baseline else _alternatives(
            acc, watch, now[label], old[label], watches, old_review.get("monitored", {}))
        if watch["alternatives"] != peers or watch["attention"] != bool(peers):
            watch.update(attention=bool(peers), alternatives=peers)
