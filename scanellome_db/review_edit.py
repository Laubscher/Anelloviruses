"""Recheck a curator-supplied replacement against the current candidate."""

from collections import defaultdict
import csv
from functools import cached_property
import json
import os
from pathlib import Path
import re
import tempfile

from .acquisition import require
from .candidate_state import open_holds, review_key, sha
from .core import DNA, accession, atomic_bytes, inventory, read_fasta, read_ictv, records, validate_orf1
from .metadata import accession_filename, fields
from .no_hit import review_sets
from .policy import CurationPolicy
from .registry import Entry, reason_code
from .review_removal import _checked, _verified
from .sample_metadata import validate_samples
from .start_revision import guard_revisions, source_file


def _host_name(host):
    return (isinstance(host, str) and re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,127}", host)
            and host.casefold() not in {"na", "unknown", "missing", "unspecified"})


def validate_correction(request):
    seq, note = request.get("sequence"), request.get("note")
    require(request.get("action") == "correct_orf1" and
            not {"review_ids", "accessions", "species", "start_nt"} & request.keys()
            and all(isinstance(request.get(k), str) and re.fullmatch("[a-f0-9]{64}", request[k])
                    for k in ("review_id", "sequence_sha256")), "Invalid correction request")
    require(isinstance(note, str) and 1 <= len(note) <= 300 and note.isprintable() and note == note.strip(),
            "Provide a single-line source or reason for the correction")
    require("host" not in request or _host_name(request["host"]), "Choose a verified host")
    require(isinstance(seq, str) and 1800 <= len(seq) <= 12000 and set(seq) <= DNA,
            "Provide a single uppercase DNA sequence of 1800 to 12000 bases")
    require(sha(seq.encode()) != request["sequence_sha256"], "The reviewed sequence is unchanged")
    validate_orf1(seq, "correction")


class ReviewLookup:
    """Index one checked snapshot, scoped to a single render or decision."""

    def __init__(self, bundle):
        self.bundle = bundle
        self.files = bundle["files"]
        self.state = bundle["state"]
        self._removals = {}

    @cached_property
    def review(self):
        return json.loads(_checked(self.files, self.state, "review.json"))

    def removals(self, genus):
        from .review_removal import eligible_removals

        if self.state.get("genus", genus) != genus:
            return {}
        if genus not in self._removals:
            self._removals[genus] = eligible_removals(genus, self.bundle)
        # Callers may add assignment keys locally, never to the exclusion list.
        return self._removals[genus].copy()

    @cached_property
    def members(self):
        return json.loads(_checked(self.files, self.state, "members.json"))

    @cached_property
    def samples(self):
        hosts = defaultdict(set)
        if "samples.json" in self.files:
            raw = self.files["samples.json"]
            require(sha(raw) == self.state.get("samples_sha256"), "Candidate samples changed")
            for key, row in validate_samples(json.loads(raw)).items():
                hosts[accession(key)].add(row["source_host"])
        return hosts

    @cached_property
    def rows(self):
        by_accession = defaultdict(list)
        for key, row in self.review["records"].items():
            by_accession[row["accession"]].append((key, row))
        return by_accession

    def stored(self, acc):
        return _resolve_host(self.files, acc, self.samples.get(acc, ()), self.rows.get(acc, ()))

    def needs_host(self, acc):
        return acc not in self.members and self.stored(acc) is None


def _resolve_host(files, acc, samples, rows):
    """None means missing. Conflicting or unrecognized values must not be overwritten."""
    hosts, archived = set(samples), set()
    for key, row in rows:
        for item in [row, *row.get("prior_holds", ())]:
            current = item is row and row["status"] == "open"
            target = hosts if current else archived
            archived.update(screen["host"] for screen in item.get("prior_screens", ()) if "host" in screen)
            if "recombination" in item:
                screen = item["recombination"]
                require(isinstance(screen, dict), "Invalid screen")
                if current:
                    require(row["reasons"] == ["multiple_species"] and "orf1" in row["kinds"]
                            and screen.get("sequence_sha256") == row["sequence_sha256"]
                            and _verified(files, key, row), "Screen does not match the reviewed record")
                if "host" in screen:
                    require(isinstance(screen["host"], str) and screen["host"], "Invalid screened host")
                    target.add(screen["host"])
            for header in item.get("headers", ()):
                if ",HOST=" in header:
                    require(accession(header) == acc, "Review header does not match the accession")
                    target.add(fields(header, strict=False)["HOST"])
    hosts.discard("NA")
    archived.discard("NA")
    if not hosts:
        return "" if archived else None
    normalized = set()
    for host in hosts | archived:
        if not isinstance(host, str):
            return ""
        name = host.replace("_", " ").strip().lower()
        if name in {"homo sapiens", "human", "homo sapiens (human)"}:
            normalized.add("Homo_sapiens")
        elif re.fullmatch("[a-z]+ [a-z]+", name):
            normalized.add(name.capitalize().replace(" ", "_"))
        else:
            return ""
    return normalized.pop() if len(normalized) == 1 else ""


def review_host(bundle, acc):
    return ReviewLookup(bundle).stored(acc) or ""


def correction_host(repo, bundle, acc, request, *, lookup=None):
    lookup = lookup or ReviewLookup(bundle)
    host = lookup.stored(acc)
    if "host" in request:
        require(host is None and acc not in lookup.members,
                "The recorded host cannot be changed by this correction")
        host = request["host"]
    path = repo.src / "lookUpTable/HOST.csv"
    require(_host_name(host) and path.is_file() and not any(p.is_symlink() for p in (path, path.parent, repo.src)),
            "Choose a verified host")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        mappings = list(csv.reader(stream))
    codes = [code for code, name in mappings if name == host]
    require(len(codes) == 1 and re.fullmatch(r"[A-Za-z0-9_-]+", codes[0])
            and sum(code == codes[0] for code, name in mappings) == 1, "No unique host code for this selection")
    return host


def _assignment_edits(genus, bundle, lookup):
    files, state = bundle["files"], bundle["state"]
    tree = json.loads(_checked(files, state, "tree_snapshot.json"))
    reps = records(_checked(files, state, "representatives.fasta").decode())
    if state["genus"] != genus or sorted(accession(h) for h, _ in reps) != tree["representatives"]:
        return {}
    existing = (h for h, _ in records(_checked(files, state, "all_sequences.fasta").decode()))
    no_hits, multiple = review_sets(genus, bundle, existing)
    assignments = {}
    for acc, seq in (no_hits | multiple).items():
        if acc in lookup.members:
            continue
        siblings = [(k, row) for k, row in lookup.rows.get(acc, ()) if row["status"] == "open"]
        if sorted(tuple(row["kinds"]) for _, row in siblings) not in (
                [("orf1",)], [("download", "orf1")], [("download",), ("orf1",)]):
            continue
        if all(row.get("registry_status_at_hold") == "review" and _verified(files, key, row)
               for key, row in siblings):
            assignments[review_key(acc, seq)] = acc
    return assignments


def eligible_corrections(genus, bundle, allow_missing_host=False, lookup=None):
    try:
        lookup = lookup or ReviewLookup(bundle)
        eligible = lookup.removals(genus)
        members = lookup.members
        eligible.update(_assignment_edits(genus, bundle, lookup))
    except (AttributeError, TypeError, KeyError, ValueError):
        return {}
    checked = {}
    for key, acc in eligible.items():
        try:
            if lookup.review["records"][key].get("metadata_only"):
                continue
            host = lookup.stored(acc) if acc not in members else None
            if acc in members or host or (allow_missing_host and host is None):
                checked[key] = acc
        except (TypeError, KeyError, ValueError):
            continue
    return checked


def _source_host(repo, path):
    parts = path.name.split(".")
    if len(parts) == 2:
        return "Homo_sapiens"
    with (repo.src / "lookUpTable/HOST.csv").open(encoding="utf-8-sig", newline="") as stream:
        candidates = {name for code, name in csv.reader(stream) if code == parts[1]}
    require(len(parts) == 3 and len(candidates) == 1, "Cannot verify the original host")
    return candidates.pop()


def _check_records(repo, genus, queries, stage, reports, threads, policy, *, revision_paths=None, recheck=None):
    from .align import Comparator
    from .candidate_quality import CandidateQualityGate, exclude_references
    from .classify import References
    from .pipeline import classify_batch, reference_flags
    from .reference_check import check_references

    hidden = set(policy.rules) | set(queries)
    baselines = {}
    for path in (repo.root / "candidates").glob("*/review.json"):
        hidden.update(key for key, _ in open_holds(json.loads(path.read_bytes())))
        baseline = path.parent / "representatives.fasta"
        if baseline.is_file():
            baselines[path.parent.name] = baseline
    reports.mkdir(exist_ok=True)
    refs = References(repo.src)
    exclude_references(refs, hidden)
    check_references(refs, reports, skip_invalid=True, allow_empty=True)
    raw = dict(genera=[], files={genus: {"hosts": {acc: host for acc, (_, host) in queries.items()}}}, searches={})
    decisions = []
    passing = [(acc, seq, genus, acc) for acc, (seq, _) in queries.items()]
    comparator = Comparator(threads=threads)
    try:
        accepted = classify_batch(
            repo, passing, refs, comparator, read_ictv(repo.src),
            reference_flags(repo, refs, raw, policy), raw, stage, reports, decisions,
            quality_gate=CandidateQualityGate(refs, hidden), previous_by_genus=baselines,
            revision_paths=revision_paths, recheck=recheck)
    finally:
        comparator.close()
    return accepted, decisions


def _classify(repo, genus, acc, seq, host, original, output, threads, policy):
    reports = output / "correction"
    reports.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=reports) as directory:
        stage = Path(directory)
        accepted, decisions = _check_records(repo, genus, {acc: (seq, host)}, stage, reports, threads, policy,
                                              revision_paths={acc: original} if original else None)
        reason = decisions[0][-1] if decisions else "incomplete classification"
        require(accepted == {acc} and decisions == [(genus, acc, "candidate", "single_species")],
                "Correction still requires review - " + reason)
        staged, = stage.glob("src/db_*/*/*.fasta")
        path = repo.root / staged.relative_to(stage)
        require(path.parent.parent.name.startswith("db_" + genus + "-") and path.parent.is_dir()
                and path.name == accession_filename(repo, acc, host)
                and not any(x.is_symlink() for x in (path, *path.parents))
                and read_fasta(staged) == [(acc, seq)]
                and (path == original if original else not os.path.lexists(path)),
                "Correction target does not match the checked record")
        return path


def correct(repo, genus, request, bundle, review, entries, output, threads, changes):
    validate_correction(request)
    require(request.get("genus", genus) == genus
            and all(isinstance(request.get(k), str) and request[k].strip() for k in ("request_id", "actor"))
            and request.get("expected_state_sha256") == bundle["state_sha256"],
            "Submit the correction from the current candidate review")
    key, seq = request["review_id"], request["sequence"]
    lookup = ReviewLookup(bundle)
    acc = eligible_corrections(genus, bundle, allow_missing_host="host" in request, lookup=lookup).get(key)
    require(acc and acc in entries, "Select an open review with a verified host")
    row, entry = review["records"][key], entries[acc]
    require(row["sequence_sha256"] == request["sequence_sha256"], "The reviewed sequence has changed")
    members = lookup.members
    original, header = None, acc
    if acc in members:
        require("host" not in request, "The recorded host cannot be changed by this correction")
        require(entry.in_database and entry.status == "integrated", "The reviewed member changed")
        original, header, old = source_file(repo, genus, acc)
        require(sha(old.encode()) == row["sequence_sha256"], "The individual sequence has changed")
        host = _source_host(repo, original)
    else:
        require(not entry.in_database and entry.status == "review" and acc not in inventory(repo.src)[1]
                and entry.reason == reason_code(row["reasons"][0]), "Review hold is no longer current")
        host = correction_host(repo, bundle, acc, request, lookup=lookup)
    require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
    policy = CurationPolicy.load(repo.curation)
    require(not policy.quality(seq), "The corrected sequence fails quality checks")
    path = _classify(repo, genus, acc, seq, host, original, output, threads, policy)
    changes.enter_context(guard_revisions(repo, [genus], [path]))
    data = f">{header}\n{seq}\n".encode("ascii")
    if original:
        require(source_file(repo, genus, acc) == (original, header, old), "Individual FASTA changed during review")
        atomic_bytes(path, data)
    else:
        with path.open("xb") as stream:
            stream.write(data)
    entries[acc] = Entry("integrated", "orf1_correction", True, entry.in_history if original else True,
                         entry.source + "|candidate_review")
    decision = {k: v for k, v in request.items() if k != "sequence"}
    decision.update(accession=acc, revised_sha256=sha(seq.encode()), path=path.relative_to(repo.root).as_posix(),
                    was_representative=acc in json.loads(bundle["files"]["tree_snapshot.json"])["representatives"])
    for item in review["records"].values():
        if item["status"] == "open" and item["accession"] == acc:
            item.update(status="superseded", resolution=decision)
    return decision


def verify_correction(bundle, request, review, members):
    row = review["records"][request["review_id"]]
    decision = row.get("resolution", {})
    acc, seq = row["accession"], request["sequence"]
    member = members.get(acc, {})
    digest = sha(seq.encode())
    require(review.get("decisions", [])[-1:] == [decision] and row["status"] == "superseded"
            and decision.get("request_id") == request["request_id"] and decision.get("revised_sha256") == digest
            and decision.get("accession") == acc and "sequence" not in decision
            and member.get("status") == "eligible" and member.get("sequence_sha256") == digest
            and not any(r["accession"] == acc and r["status"] == "open" for r in review["records"].values()),
            "The corrected record was not accepted")
    for name in ("all_sequences.fasta", "representatives.fasta"):
        hits = [s for h, s in records(bundle["files"][name].decode()) if accession(h) == acc]
        required = name == "all_sequences.fasta" or decision["was_representative"]
        require(hits == [seq] or (not required and not hits), "Missing or inconsistent corrected export")
