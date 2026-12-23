"""Review ownership, optimistic concurrency and projections for genus-independent ORF1s."""

from collections import defaultdict
from copy import deepcopy
from functools import lru_cache
import json
from pathlib import Path
import re

from . import registry
from .align import METHOD
from .candidate_state import json_bytes, sha
from .codons import amino_options
from .config import GENERA, GROUPS, UNCLASSIFIED
from .core import accession, records
from .metadata import ALPHA_GROUPS, fields
from .mirror_catalog import exemplars, genera
from .unclassified import PREFIX, SOURCES, add_sources, export, local_reader

BASE = "curation/unclassified/"
STATE = BASE + "registry.json"
GUIDES = "config/unclassified_placements.json"
SCHEMA = "scanellome-unclassified-v1"
ID = re.compile("[A-Za-z][A-Za-z0-9_-]{0,95}")
UUID = re.compile("[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}")
EMPTY = dict(status="open", genus="", group="", species="", metadata={}, note="",
             provisional_genus=False, provisional_species=False)
META = {"host", "name", "isolate", "country", "date"}


def state(read):
    raw = read(STATE)
    data = json.loads(raw) if raw else dict(schema=SCHEMA, records={}, receipts={})
    if data["schema"] != SCHEMA or set(data) != {"schema", "records", "receipts"}:
        raise ValueError("Invalid Unclassified curation registry")
    return data


def owned(root):
    return set(state(local_reader(root))["records"])


def current_genus_hint(hint):
    """Keep the placement, but never publish comparisons from another method."""
    if "identities" not in hint:
        return hint
    scores = hint["identities"] if isinstance(hint["identities"], list) else []
    current = [s for s in scores if isinstance(s, dict) and s.get("identity_method") == METHOD["revision"]]
    if hint["identities"] != current:
        return dict(hint, identities=current, identity_refresh_pending=True)
    return hint


def placement_digest(hint):
    ignored = {"identities", "identity_refresh_pending", "species_review"}
    return sha(json_bytes({k: v for k, v in hint.items() if k not in ignored}))


def _source(read, manual):
    raw_rows, fasta = export(read, manual=manual)
    add_sources(raw_rows, read(SOURCES))
    initial = json.loads(read(GUIDES) or b"{}")
    seqs = {accession(h): s for h, s in records(fasta.decode())}
    if not set(manual) <= seqs.keys():
        raise ValueError("The source of a curated ORF1 is no longer available")
    for item in raw_rows:
        key = item["accession"]
        seq = seqs[key]
        digest = sha(seq.encode())
        hint = item.pop("genus_hint", None) or initial.get(key, {})
        if (hint.get("sequence_sha256"), hint.get("version")) != (digest, item["version"]):
            hint = {}
        evidence = item.pop("projection_evidence", {})
        if hint and evidence.get("placement_sha256") == placement_digest(hint):
            # Derived scores must never replace a corrected placement or its original provenance.
            hint = dict(hint)
            for name in ("identities", "identity_refresh_pending", "species_review"):
                if name in evidence:
                    hint[name] = evidence[name]
        saved = manual.get(key, {})
        if saved and (saved["version"] != item["version"] or saved["sequence_sha256"] != digest):
            raise ValueError("Manual ORF1 changed for " + key)
        yield dict(item, nt=seq, sequence_sha256=digest, genus_hint=hint,
                   current=saved.get("current", dict(deepcopy(EMPTY), auto_projection=True)), history=saved.get("history", []))


def destination(row):
    cur = row["current"]
    if cur["status"] in {"excluded", "deferred"}:
        return ""
    if row["history"] and not cur.get("auto_projection"):
        return cur["genus"]
    hint = row["genus_hint"]
    if (hint.get("method") in ("clade", "clade_and_study") and hint.get("candidate") in GENERA.values()
            and hint["candidate"] == hint.get("genus")):
        return hint["candidate"]
    return ""


def _fasta(row, genus):
    cur = row["current"]
    group = cur["group"] if row["history"] and not cur.get("auto_projection") else row["genus_hint"].get("group", "")
    if genus == GENERA["alpha"]:
        group = ALPHA_GROUPS[group or "NA"]
    elif genus not in GROUPS or group in ("NA", ""):
        group = "n/a"
    host = "_".join((cur["metadata"].get("host") or row.get("host") or "").split())
    if host == "NA" or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_.-]*", host):
        host = "n/a"
    species = cur["species"] or "Unclassified"
    if cur["provisional_species"] and not species.startswith("Unclassified-"):
        species = "Unclassified-" + species
    return (f'>{row["accession"]},GENUS={genus},GROUP={group},SPECIES={species},'
            f'GENOTYPE=n/a,HOST={host},ICTV=False\n{row["nt"]}\n').encode("ascii")


def automatic_fasta(root, genus):
    read = local_reader(root)
    if read(PREFIX + "review.json") is None:
        return b""
    return b"".join(_fasta(r, genus) for r in _source(read, {}) if destination(r) == genus)


def unassigned_fasta(rows):
    return b"".join(_fasta(r, UNCLASSIFIED) for r in rows
                    if not destination(r) and r["current"]["status"] != "excluded")


def _translate(seq):
    flags = []
    result = [amino_options(seq[i:i + 3]) for i in range(0, len(seq), 3)]
    if seq[:3] != "ATG":
        flags.append("Check start codon")
    if result and result[-1] == {"*"}:
        result.pop()
    else:
        flags.append("Missing terminal stop")
    if any("*" in item for item in result):
        flags.append("Internal or possible stop")
    if any(len(item) != 1 for item in result):
        flags.append("Ambiguous translation")
    return "".join(next(iter(opt)) if len(opt) == 1 else "X" for opt in result), flags


def inventory(read, revision):
    """Read a single Git revision. Keep the original name separate from study labels."""
    read = lru_cache(maxsize=None)(read)
    audit = state(read)
    rows = list(_source(read, audit["records"]))
    from .unclassified_species import attach_reports
    attach_reports(rows, read)
    duplicates = defaultdict(set)
    species = {g: set() for g in genera()}
    groups = defaultdict(set)
    groups[GENERA["alpha"]].update(ALPHA_GROUPS)
    for g, sp in exemplars().values():
        species[g].add(sp.replace(" ", "_"))
    for row in rows:
        duplicates[row["sequence_sha256"]].add(row["accession"])
    versions = []
    occupied = set()
    seen = set()
    for g in GENERA.values():
        folder = "candidates/" + g + "/"
        data = json.loads(read(folder + "state.json") or b"{}")
        if data.get("target_version"):
            versions.append(data["target_version"])
        descriptor = json.loads(read(folder + "tree_snapshot.json") or b"{}")
        projected = set(descriptor.get("curation_overlay", []))
        raw = read(folder + "all_sequences.fasta") or read(folder + "representatives.fasta") or b""
        for h, seq in records(raw.decode()):
            key = accession(h)
            if key in projected:
                seen.add((key, g))
                continue
            occupied.add(key)
            digest = sha(seq.encode())
            if digest in duplicates:
                duplicates[digest].add(key)
            tags = fields(h, strict=False)
            name = tags.get("SPECIES", "")
            if name.startswith(g + "_") and ID.fullmatch(name):
                species[g].add(name)
            if g in GROUPS and g != GENERA["alpha"]:
                group = tags.get("GROUP", "n/a")
                groups[g].add("NA" if group == "n/a" else group)
    observed = defaultdict(set)
    log = json.loads(read(PREFIX + "review.json") or b"{}")
    for key, versions_seen in log.get("observed_versions", {}).items():
        observed[key].update(versions_seen)
    survey = read("mirror/family.tsv")
    if survey:
        for line in survey.decode().splitlines()[1:]:
            version = line.split("\t")[0]
            observed[accession(version)].add(version)
    for row in rows:
        key = row["accession"]
        dest = destination(row)
        row["original"] = {name: row.get(name) or "" for name in META}
        row["aa"], flags = _translate(row["nt"])
        if row.get("study", {}).get("partial") == "1":
            flags.append("Reported partial ORF1")
        if row.get("host_review"):
            flags.append("Host review required")
        if key in occupied or key in exemplars():
            flags.append("Protected accession")
        if not row.get("host") or row["host"] == "NA":
            flags.append("Unknown host")
        newer = sorted(k for k in observed[key] if k != row["version"]
                       and int(k.split(".")[-1]) > int(row["version"].split(".")[-1] if "." in row["version"] else 0))
        if newer:
            flags.append("New GenBank version available: " + ", ".join(newer))
        row["duplicates"] = sorted(duplicates[row["sequence_sha256"]] - {key})
        row["flags"] = flags
        row["identities"] = row["genus_hint"].get("identities", [])
        row["tree"] = dest.lower() + ".html" if (key, dest) in seen else ""
        row["token"] = sha(json_bytes({k: v for k, v in row.items() if k not in ("tree", "aa", "nt")}))
        # Evidence filtering must not invalidate drafts for an unchanged source record.
        row["genus_hint"] = current_genus_hint(row["genus_hint"])
        row["identities"] = row["genus_hint"].get("identities", [])
    if versions:
        from .metadata import version
        release = max(versions, key=version)
    else:
        release = "2026.2"
    return rows, dict(revision=revision, release=release, catalogue=list(GENERA.values()),
                      genera=sorted(genera()), species={k: sorted(v) for k, v in species.items()},
                      groups={k: sorted(v) for k, v in groups.items()}, receipts=audit["receipts"])


def _require(cond, msg):
    if not cond:
        raise ValueError(msg)


def _text(value, maximum):
    return isinstance(value, str) and len(value) <= maximum and not re.search(r"[\x00-\x08\x0b-\x1f\x7f]", value)


def _validate(value, context, row):
    _require(isinstance(value, dict) and set(value) == set(EMPTY) - {"status"}, "Invalid update fields")
    for key in ("genus", "group", "species"):
        _require(isinstance(value[key], str) and (not value[key] or ID.fullmatch(value[key])),
                 "Invalid " + key)
    for key in ("provisional_genus", "provisional_species"):
        _require(type(value[key]) is bool, "Invalid provisional status")
    genus, group, sp = (value[key] for key in ("genus", "group", "species"))
    if value["provisional_genus"]:
        _require(genus and genus.lower() not in {s.lower() for s in [*genera(), UNCLASSIFIED]},
                 "Choose a distinct provisional genus identifier")
    else:
        _require(not genus or genus in genera(), "Unknown genus. Mark a new genus provisional.")
    _require(not group or genus not in GROUPS or group in context["groups"].get(genus, []) or
             (genus != GENERA["alpha"] and re.fullmatch("[A-Z]|NA", group)), "Unknown group for this genus")
    if sp and row.get("review_reason") == "multiple_species":
        screen = row["recombination"]
        _require(screen["status"] in {"signal", "no_signal"}, "Complete 3SEQ before assigning a species")
        from .metadata import species_name
        matched = {species_name(s.split("-", 1)[0], s) for s in screen["species"]}
        _require(sp in matched and not value["provisional_species"],
                 "Choose a species from the current screen")
    if value["provisional_species"]:
        _require(sp and sp.lower() != "unclassified" and
                 all(sp not in names for names in context["species"].values()), "Choose a new species identifier")
    elif sp:
        _require(sp in context["species"].get(genus, []) if genus else
                 any(sp in names for names in context["species"].values()), "Species and genus do not match")
    if genus in genera() - set(GENERA.values()):
        _require(not ({"Reported partial ORF1", "Internal or possible stop", "Missing terminal stop",
                       "Ambiguous translation"} & set(row["flags"])), "External mirrors require complete ORF1s")
    meta = value["metadata"]
    _require(isinstance(meta, dict) and set(meta) <= META and all(_text(x, 200) for x in meta.values())
             and _text(value["note"], 1000), "Invalid note or metadata")


def _change(edit, row, context):
    _require(isinstance(edit, dict) and edit.get("token") == row["token"], "Record changed. Reload " + row["accession"])
    _require("Protected accession" not in row["flags"], "Cannot change a protected accession")
    action = edit.get("action")
    _require(action in ("save", "exclude", "restore", "defer", "undo"), "Unknown review action")
    keys = {"action", "accession", "token", "reason"}
    if "keep_projection" in edit:
        _require(action == "save" and edit["keep_projection"] is True, "Invalid projection request")
        keys.add("keep_projection")
    _require(set(edit) == (keys | {"value"} if action == "save" else keys), "Invalid decision fields")
    _require(_text(edit["reason"], 1000) and edit["reason"].strip(), "A reason is required")
    current = row["current"]
    if action == "undo":
        _require(row["history"], "No decision to undo")
        return deepcopy(row["history"][-1]["before"])
    if action == "restore":
        _require(current["status"] in {"excluded", "deferred"}, "Only excluded or deferred records can be restored")
        return dict(current, status="resolved" if current["genus"] and current["species"] else "open")
    _require(current["status"] != "excluded", "Restore the record before making changes")
    if action in ("defer", "exclude"):
        return dict(current, status="deferred" if action == "defer" else "excluded")
    value = edit["value"]
    _validate(value, context, row)
    if edit.get("keep_projection"):
        _require(current.get("auto_projection") and destination(row)
                 and not any(value[k] for k in ("genus", "group", "species")),
                 "Only metadata and notes can keep an automatic genus placement")
        return dict(value, status="open", auto_projection=True)
    return dict(value, status="resolved" if value["genus"] and value["species"] else "open")


def _entry(current, review_reason="no_hit"):
    status = current["status"]
    status, reason = {"excluded": ("excluded", "manual_withdrawal"),
                      "deferred": ("deferred", "manual_review")}.get(status, ("review", review_reason))
    return registry.Entry(status, reason, False, False, "unclassified_curation")


def _projections(rows):
    out = defaultdict(bytes)
    for row in rows:
        if not row["history"]:
            continue
        dest = destination(row)
        if dest:
            _require(ID.fullmatch(dest), "Invalid projection destination")
            folder = ("by_genus" if dest in GENERA.values() else
                      "external_genera" if dest in genera() else "provisional")
            out[BASE + folder + "/" + dest + ".fasta"] += _fasta(row, dest)
    return dict(out)


def _write(root, updates):
    from .screening.survey_registry import _write as replace
    before, after = {}, {}
    for name, data in updates.items():
        p = root / name
        if p.resolve() != p or p.is_symlink() or not p.is_relative_to(root):
            raise ValueError("Invalid curation path")
        if p.exists():
            before[name] = p.read_bytes()
        if data is not None:
            after[name] = data
    replace(root, before, after)


def apply_request(root, payload, actor, date):
    """Validate the entire batch before writing anything. Call under the candidate lease."""
    root = Path(root).resolve()
    read = local_reader(root)
    audit = state(read)
    _require(isinstance(payload, dict) and set(payload) == {"schema", "request_id", "revision", "release", "edits"}
             and payload["schema"] == SCHEMA and isinstance(payload["request_id"], str)
             and UUID.fullmatch(payload["request_id"]) and isinstance(payload["revision"], str)
             and re.fullmatch("[a-f0-9]{40}", payload["revision"]), "Invalid request envelope")
    _require(actor and date and isinstance(payload["edits"], list) and 1 <= len(payload["edits"]) <= 200,
             "Select one to 200 records")
    rid = payload["request_id"]
    checksum = sha(json_bytes(payload))
    if rid in audit["receipts"]:
        prior = audit["receipts"][rid]
        _require(prior["sha256"] == checksum and prior["status"] == "applied", "Request ID already used")
        return prior["genera"]
    rows, context = inventory(read, payload["revision"])
    _require(payload["release"] == context["release"], "Candidate release changed. Reload first.")
    by_id = {row["accession"]: row for row in rows}
    prior = _projections(rows)
    entries = registry.parse(read("src/accessions.tsv"))
    seen, affected = set(), set()
    for edit in payload["edits"]:
        _require(isinstance(edit, dict) and isinstance(edit.get("accession"), str), "Missing accession")
        key = edit["accession"]
        _require(key not in seen and key in by_id, "Duplicate or unavailable record")
        seen.add(key)
        row = by_id[key]
        before = row["current"]
        after = _change(edit, row, context)
        affected.add(destination(row))
        event = dict(request_id=rid, action=edit["action"], actor=actor, date=date,
                     before=before, after=after, reason=edit["reason"], revision=payload["revision"])
        row["current"], row["history"] = after, [*row["history"], event]
        affected.add(destination(row))
        audit["records"][key] = {k: row[k] for k in ("current", "history", "version", "sequence_sha256", "original")}
        entries[key] = _entry(after, row.get("review_reason", "no_hit"))
    linked = {}
    for row in rows:
        cur = row["current"]
        if cur["provisional_species"] and cur["genus"] and cur["status"] != "excluded":
            _require(linked.setdefault(cur["species"], cur["genus"]) == cur["genus"],
                     "One provisional species cannot span two genera")
    affected = sorted(affected.intersection(GENERA.values()))
    audit["receipts"][rid] = dict(status="applied", actor=actor, date=date, sha256=checksum, genera=affected)
    out = _projections(rows)
    for name, data in prior.items():
        _require(read(name) == data, "Curation FASTA changed outside the registry")
    for name in out.keys() - prior.keys():
        _require(read(name) is None, "Curation destination already exists")
    updates = {name: out.get(name) for name in prior.keys() | out.keys()}
    raw = registry.encode(entries)
    updates.update({STATE: json_bytes(audit), "src/accessions.tsv": raw, "src/accessions.json": registry.json_bytes(raw)})
    _write(root, updates)
    return affected
