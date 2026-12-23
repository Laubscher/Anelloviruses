"""Versioned evidence for open projections. Only the classifier changes ownership."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
import json
import os
import sys
from pathlib import Path

from .align import Comparator, METHOD
from .candidate_state import json_bytes, repository, sha
from .config import GENERA, UNCLASSIFIED
from .core import SPECIES_BOUNDARY, accession, atomic_bytes, records
from .metadata import fields
from .nt_store import GroupStore
from .registry import PENDING_TAXONOMY, parse
from .unclassified import PREFIX, local_reader


def _references(read, genus, entries):
    """Use every eligible named member of the genus, including non-representatives."""
    folder = f"candidates/{genus}/"
    state = json.loads(read(folder + "state.json") or b"{}")
    raw = read(folder + "all_sequences.fasta")
    members = read(folder + "members.json")
    if not raw or not members:
        return {}, None
    if (state.get("all_sequences_sha256") != sha(raw) or state.get("members_sha256") != sha(members)
            or state.get("genus") != genus):
        raise ValueError("Changed species review inputs for " + genus)
    eligible = {k: v for k, v in json.loads(members).items() if v["status"] == "eligible"}
    refs = {}
    for header, seq in records(raw.decode("ascii")):
        key = accession(header)
        if key not in eligible:
            continue
        tags = fields(header)
        digest = sha(seq.encode("ascii"))
        if tags["GENUS"] != genus or digest != eligible.pop(key)["sequence_sha256"]:
            raise ValueError("Inconsistent species reference " + key)
        species = tags["SPECIES"]
        entry = entries.get(key)
        if not species.startswith(genus + "_") or not entry or entry.status != "integrated" or not entry.in_database:
            continue
        if PENDING_TAXONOMY not in entry.reason.split("|"):
            refs[key] = (species, digest, seq)
    if eligible:
        tree = read(folder + "tree_snapshot.json")
        if not tree or state.get("tree_snapshot_sha256") != sha(tree):
            return {}, None
        omitted = {item["accession"] for item in json.loads(tree).get("omitted_records", ())}
        if not eligible.keys() <= omitted:
            return {}, None
    if not refs:
        return {}, None
    fingerprint = sha(json_bytes({k: v[:2] for k, v in refs.items()}))
    return refs, fingerprint


def _binding(row, genus, fingerprint):
    return dict(method=METHOD["revision"], method_sha256=sha(json_bytes(METHOD)), genus=genus,
                version=row["version"], sequence_sha256=row["sequence_sha256"], references_sha256=fingerprint)


def _current(report, binding):
    return (isinstance(report, dict) and binding["references_sha256"] is not None
            and binding.items() <= report.items() and report.get("status") != "incomplete")


def _assess(row, refs, binding, store, comparator):
    counts = Counter(label for label, _, _ in refs.values())
    above = Counter()
    best, missing = {}, []
    key = row["accession"]
    compared = 0

    def record(ref, m, n):
        nonlocal compared
        compared += 1
        label = refs[ref][0]
        score = Fraction(100 * m, n)
        if score > SPECIES_BOUNDARY:
            above[label] += 1
        if label not in best or (-score, ref) < (-best[label][0], best[label][1]):
            best[label] = score, ref, m, n

    for ref, (_, digest, _) in refs.items():
        if ref == key:
            raise ValueError("Projection also present as a reference: " + key)
        pair = store.lookup(key, ref, row["sequence_sha256"], digest)
        if pair is None:
            missing.append(ref)
        else:
            record(ref, *pair)
    if missing:
        def measure(ref):
            try:
                return comparator.compare(refs[ref][2], row["nt"])[1:]
            except ValueError:
                return None

        results = comparator.pool.map(measure, missing) if comparator.pool else map(measure, missing)
        for ref, pair in zip(missing, results, strict=True):
            if pair is not None:
                record(ref, *pair)
    hits = [dict(species=label, reference=ref, identity=round(float(score), 5),
                 matches=m, denominator=n, above=above[label], total=counts[label])
            for label, (score, ref, m, n) in sorted(best.items(), key=lambda item: (-item[1][0], item[0]))
            if score >= SPECIES_BOUNDARY]
    if not compared or compared != len(refs):
        status = "incomplete"
    elif len(above) > 1:
        status = "multiple_species"
    elif above:
        status = "single_species"
    else:
        status = "exactly_69" if hits else "no_hit"
    return dict(binding, status=status, compared=compared, total=len(refs), hits=hits)


def attach_reports(rows, read):
    """Validate the saved input set at the revision used for the page and for edits."""
    from .unclassified_curation import destination

    groups = defaultdict(list)
    for row in rows:
        hint = row["genus_hint"]
        if "species_review" not in hint:
            continue
        row["genus_hint"] = hint = dict(hint)
        report = hint.pop("species_review")
        genus = destination(row)
        if genus in GENERA.values() and not row["current"].get("species"):
            groups[genus].append((row, report))
    if not groups:
        return
    entries = parse(read("src/accessions.tsv"))
    for genus, items in groups.items():
        _, fingerprint = _references(read, genus, entries)
        for row, report in items:
            binding = _binding(row, genus, fingerprint)
            if isinstance(report, dict) and binding.items() <= report.items() and (
                    fingerprint or report.get("status") == "incomplete"):
                row["species_review"] = report
            else:
                row["genus_hint"]["species_refresh_pending"] = True


def refresh(root, selected, threads=1):
    """Revisit projections in selected genera without expanding the NCBI request."""
    from .genus_review import anchor_identities
    from .review_reasons import _cases
    from .screening.genus_guide import panel
    from .unclassified_curation import _source, destination, placement_digest

    read = lru_cache(None)(local_reader(root))
    raw = read(PREFIX + "review.json")
    if not raw:
        return {}
    all_queues = UNCLASSIFIED in selected
    rows = [r for r in _source(read, {}) if not r.get("host_review") and r["genus_hint"]
            and (all_queues or destination(r) in selected)]
    if not rows:
        return {}
    ledger = json.loads(raw)
    cases = {acc: item for acc, _, item, _ in _cases(ledger, species_reviews=True)}
    entries = parse(read("src/accessions.tsv"))
    anchors = None
    groups = defaultdict(list)
    for row in rows:
        groups[destination(row)].append(row)
    reports = {}
    comparator = Comparator(threads=threads)
    try:
        for genus, group in groups.items():
            refs, fingerprint = _references(read, genus, entries) if genus in GENERA.values() else ({}, None)
            store = None
            for row in group:
                key = row["accession"]
                hint = dict(row["genus_hint"])
                ids = {a for side in ("nt", "aa") for a in (hint.get(side) or {}).get("anchors", [])}
                if ids:
                    if anchors is None:
                        anchors = panel(repository(root), {r["accession"] for r in rows})
                    found = {a: anchors[a] for a in ids if a in anchors}
                    guide = {"nt": {"anchors": sorted(found)}}
                    hint["identities"] = anchor_identities(found, row["nt"], guide, comparator)
                    hint.pop("identity_refresh_pending", None)
                    if len(hint["identities"]) != len(ids):
                        hint["identity_refresh_pending"] = True
                if genus in GENERA.values():
                    binding = _binding(row, genus, fingerprint)
                    if not _current(hint.get("species_review"), binding):
                        if store is None:
                            store = GroupStore(root, genus)
                        hint["species_review"] = _assess(row, refs, binding, store, comparator)
                    reports[key] = hint["species_review"]["status"]
                if key in cases and hint != row["genus_hint"]:
                    saved = {"placement_sha256": placement_digest(hint)}
                    for name in ("identities", "identity_refresh_pending", "species_review"):
                        if name in hint:
                            saved[name] = hint[name]
                    cases[key]["projection_evidence"] = saved
    finally:
        comparator.close()
    if ledger != json.loads(raw):
        atomic_bytes(Path(root) / PREFIX / "review.json", json_bytes(ledger))
    if os.environ.get("GITHUB_ACTIONS") == "true":
        for key, status in sorted(reports.items()):
            if status != "no_hit":
                print(f"::warning file={PREFIX}review.json::{key} - {status}. Review the species "
                      "on the Unclassified page before publication.", file=sys.stderr)
    return reports
