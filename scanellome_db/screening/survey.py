"""Incremental family survey. A retained record is not a published representative."""

from collections import Counter
import csv
from datetime import datetime, timezone
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from .. import align, registry
from ..config import GENERA, locked, save_json
from ..core import (
    DNA, InvalidORF1, accession, atomic_bytes, digest, extract_orfs, fasta_accessions, inventory,
    read_fasta, validate_extraction, write_fasta, write_tsv,
)
from ..genbank_orf1 import DECISIONS
from ..metadata import fields, previous
from ..ncbi import NCBI
from ..policy import CurationPolicy
from .discovery import discover
from .hosts import HostResolver

FIELDS = (
    "accession", "accession_version", "utc", "source", "organism", "genus",
    "host", "normalized_host", "host_class", "host_evidence", "minimum_nt",
    "minimum_reason", "division", "annotation", "orf1_nt", "quality", "signal",
    "nearest_genus", "nearest_accession", "identity_pct", "matches", "denominator",
    "threshold_pct", "panel_sha256", "decision", "reason",
)


def route(kind, signal):
    if kind == "primate":
        return "KEEP", "primate"
    if signal == "positive":
        return "KEEP", "genus_signal"
    if kind == "non_primate" and signal == "negative":
        return "OUT", "non_primate_no_genus_signal"
    return "PENDING", "unknown_host" if kind == "unknown" else "incomplete_comparison"


def minimum(genus, host):
    if host.lemur:
        return 1500, "lemur"
    if genus.strip().lower() in {"", "unclassified", "unassigned", "unknown", "na", "n/a"}:
        return 1500, "unclassified_genus"
    return 1800, "characterized_genus"


def known_accessions(repo):
    _, present, history, excluded = inventory(repo.src)
    return {k.upper() for k in present | history | excluded} | archived_accessions(repo)


def archived_accessions(repo):
    known = set()
    for path in (repo.root / "candidates").glob("*/all_sequences.fasta"):
        if path.stat().st_size:
            known.update(fasta_accessions(path))
    for path in repo.fasta.glob("*.fasta"):
        known.update(fasta_accessions(path))
    return {k.upper() for k in known}


def local(path, known, limit, stats):
    rows = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        names = reader.fieldnames or []
        if not {"accession", "host", "genus"} <= set(names) or len(set(names)) != len(names):
            raise ValueError("TSV requires unique columns including accession, host and genus")
        for record in reader:
            if None in record or None in record.values():
                raise ValueError(f"Invalid TSV line {reader.line_num}")
            row = {k: v.strip() for k, v in record.items()}
            key = row["accession"].upper()
            if not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9](?:\.[1-9][0-9]*)?", key):
                raise ValueError("Invalid accession.version " + key)
            if key in rows and rows[key] != row:
                raise ValueError("Conflicting local records for " + key)
            rows[key] = row
    new = {}
    for key, row in rows.items():
        acc = accession(key)
        if acc in known:
            continue
        if acc in new:
            raise ValueError("Multiple versions of " + acc)
        new[acc] = dict(row, accession=key, source=row.get("source") or path.name)
    stats.update(hits=len(rows), eligible=len(new))
    for k in sorted(new)[:limit]:
        yield new[k]


class Panel:
    """Compare to the latest eligible representatives from every catalogue genus."""

    def __init__(self, repo):
        self.records = []
        sources, excluded = {}, {}
        entries = registry.parse(repo.history.read_bytes()) if repo.history.name == "accessions.tsv" else {}
        for genus in GENERA.values():
            path = previous(repo, genus)
            sources[genus] = {"file": path.name, "sha256": digest(path)}
            start = len(self.records)
            for header, seq in read_fasta(path):
                key, tags = accession(header), fields(header, strict=False)
                if tags.get("GENUS") != genus:
                    raise ValueError("Wrong reference genus in " + str(path))
                entry = entries.get(key)
                if entry and (entry.status in registry.BLOCKED or
                              registry.PENDING_TAXONOMY in entry.reason.split("|")):
                    excluded[key] = entry.reason
                    continue
                try:
                    align.coding_translation(seq)
                except InvalidORF1 as exc:
                    excluded[key] = str(exc)
                    continue
                self.records.append((genus, key, seq))
            if len(self.records) == start:
                raise ValueError("No eligible representatives for " + genus)
            sources[genus]["eligible"] = len(self.records) - start
        self.info = dict(sources=sources, excluded=excluded, method=align.METHOD)
        self.sha = sha256(json.dumps(self.info, sort_keys=True).encode()).hexdigest()

    def measure(self, query, comparator, cutoff):
        scores = comparator.compare_many((s for _, _, s in self.records), query)
        best = None
        for (genus, key, _), hit in zip(self.records, scores, strict=True):
            if hit is None:
                raise ValueError("Incomplete reference panel comparison")
            if best is None or hit[0] > best[0]:
                best = (*hit, genus, key)
        score, matches, denominator, genus, key = best
        return dict(
            signal="positive" if score >= cutoff else "negative",
            nearest_genus=genus, nearest_accession=key, identity_pct=f"{float(score):.6f}",
            matches=matches, denominator=denominator, panel_sha256=self.sha,
        )


def prepare(rows, resolver, repo, threads, now, folder):
    result, inputs, minima, sequences = {}, [], {}, {}
    for r in rows:
        acc = accession(r["accession"])
        if acc in result:
            raise ValueError("Duplicate new accession " + acc)
        host = resolver.resolve(r["host"])
        nt, reason = minimum(r["genus"], host)
        data = result[acc] = dict(
            accession=acc, accession_version=r["accession"], utc=now, source=r["source"],
            host=r["host"], normalized_host=host.normalized, host_class=host.kind,
            host_evidence=host.evidence, genus=r["genus"], organism=r.get("organism", ""),
            minimum_nt=nt, minimum_reason=reason, division=r.get("division", "").upper(),
            annotation=r.get("annotation", "no_orf1_annotation"), signal="not_assessed",
        )
        orf, genome = r.get("orf1", "").upper(), r.get("sequence", "").upper()
        if (orf and genome) or set(orf + genome) - DNA:
            raise ValueError("Expected a single nucleotide sequence for " + acc)
        if data["division"] in {"PAT", "SYN"}:
            data["quality"] = "patent_or_synthetic"
        elif DECISIONS[data["annotation"]] != "eligible":
            data["quality"] = data["annotation"]
        elif orf:
            sequences[acc] = orf
        elif genome and len(genome) >= nt:
            inputs.append((acc, genome))
            minima[acc] = nt
        else:
            data["quality"] = "short_record" if genome else "missing_sequence"
    if inputs:
        with TemporaryDirectory(dir=folder) as tmp:
            unique, issues = extract_orfs(inputs, repo.src, tmp, threads=threads,
                                          minimum_by_accession=minima)
        sequences.update(unique)
        for key, reason, _ in issues:
            result[key]["quality"] = reason
    policy = CurationPolicy()
    for key, seq in list(sequences.items()):
        record = result[key]
        record["orf1_nt"] = len(seq)
        try:
            validate_extraction(seq, key, minimum=record["minimum_nt"])
            record["quality"] = "|".join(policy.quality(seq)) or "pass"
        except InvalidORF1:
            record["quality"] = "short_orf1" if len(seq) < record["minimum_nt"] else "invalid_orf1"
        if record["quality"] != "pass":
            del sequences[key]
    return result, sequences


def save_batch(stage, rows, sequences, summary, panel):
    out = {}
    grouped = Counter()
    for key, row in rows.items():
        row["decision"], row["reason"] = route(row["host_class"], row["signal"])
        grouped[row["decision"]] += 1
        if row["decision"] == "OUT":
            if row["quality"] != "pass" or key not in sequences or not row.get("panel_sha256"):
                raise ValueError("Missing evidence for OUT")
            out[key] = registry.Entry("excluded", row["reason"], False, False, "survey_2026_2")
    if sum(grouped.values()) != summary["processed"]:
        raise ValueError("Mismatch in survey counts")

    def report(name, condition):
        write_tsv(stage / name, FIELDS, (
            [r.get(f, "") for f in FIELDS] for r in rows.values() if condition(r)
        ))

    report("ledger.tsv", lambda r: True)
    report("non_primates.tsv", lambda r: r["decision"] == "OUT")
    report("pending.tsv", lambda r: r["decision"] == "PENDING")
    report("unclassified.tsv", lambda r: r["decision"] == "KEEP" and r["signal"] != "positive")
    (stage / "registry_out.tsv").write_bytes(registry.encode(out))
    for decision, filename in [("KEEP", "kept.fasta"), ("PENDING", "pending.fasta")]:
        write_fasta(stage / filename, ((rows[k]["accession_version"], s)
                                      for k, s in sequences.items() if rows[k]["decision"] == decision))
    if panel:
        save_json(stage / "panel.json", panel.info)
    summary.update(counts={k: grouped[k] for k in ("KEEP", "OUT", "PENDING")},
                   ledger_sha256=digest(stage / "ledger.tsv"),
                   kept_fasta_sha256=digest(stage / "kept.fasta"),
                   pending_fasta_sha256=digest(stage / "pending.fasta"))
    save_json(stage / "summary.json", summary)


def prior_rows(folder):
    summary = json.loads((folder / "summary.json").read_text())
    if summary["ledger_sha256"] != digest(folder / "ledger.tsv"):
        raise ValueError("Changed survey ledger in " + str(folder))
    with (folder / "ledger.tsv").open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != summary["processed"] or len({x["accession"] for x in rows}) != len(rows):
        raise ValueError("Incomplete survey ledger")
    return rows, summary


def retry(folder, known):
    rows, summary = prior_rows(folder)
    eligible = {r["accession"]: r for r in rows if r["accession"] not in known
                and r["decision"] != "OUT" and r["quality"] == "pass"}
    sequences = {}
    for prefix in ("kept", "pending"):
        path = folder / (prefix + ".fasta")
        if summary[prefix + "_fasta_sha256"] != digest(path):
            raise ValueError("Changed survey sequences")
        for header, seq in read_fasta(path):
            key = accession(header)
            if key in eligible:
                if key in sequences or header != eligible[key]["accession_version"]:
                    raise ValueError("Inconsistent survey FASTA")
                sequences[key] = seq
    if sequences.keys() != eligible.keys():
        raise ValueError("Missing survey sequences")
    return eligible, sequences


def record_exclusions(repo, batch, summary):
    """Caller holds the exclusive source lock. Never rewrite a known decision."""
    additions = registry.parse((batch / "registry_out.tsv").read_bytes())
    if not additions:
        return 0
    if digest(repo.history) != summary["registry_sha256"]:
        raise ValueError("Registry changed during the survey")
    before = repo.history.read_bytes()
    entries = registry.parse(before)
    if additions.keys() & entries.keys():
        raise ValueError("Unexpected existing accession in OUT")
    target = repo.src / "accessions.json"
    if target.is_symlink() or (target.exists() and target.read_bytes() != registry.json_bytes(before)):
        raise ValueError("Inconsistent registry JSON. Rebuild it before recording exclusions.")
    updated = registry.encode({**entries, **additions})
    derived = registry.json_bytes(updated)
    atomic_bytes(repo.history, updated)
    try:
        atomic_bytes(target, derived)
    except Exception:
        atomic_bytes(repo.history, before)
        raise
    return len(additions)


def run(repo, args, client=None):
    if args.threads < 1 or (args.limit is not None and args.limit < 1):
        raise ValueError("Use a positive thread count and limit")
    cutoff = None
    if args.genus_identity is not None:
        if not re.fullmatch(r"[0-9]{1,3}(?:\.[0-9]{1,6})?", args.genus_identity):
            raise ValueError("Expected a percentage for --genus-identity")
        cutoff = Fraction(args.genus_identity)
        if not 0 < cutoff <= 100:
            raise ValueError("Expected a percentage greater than 0 and at most 100")
    if args.record_out and (args.check or not cutoff or repo.history.name != "accessions.tsv"):
        raise ValueError("--record-out requires --genus-identity, a TSV registry and a full comparison")
    if args.rescore and (not cutoff or args.limit or args.check):
        raise ValueError("--rescore requires --genus-identity and a complete saved batch")
    base = repo.root / "work" / "2026.2" / "survey"
    if base.resolve() != base:
        raise ValueError("Unexpected symlink in survey path")
    with locked(repo.src, shared=args.check):
        known = known_accessions(repo)
        now = datetime.now(timezone.utc)
        summary = dict(utc=now.isoformat(), commit=repo.revision(), known=len(known),
                       threshold_pct=args.genus_identity, registry_sha256=digest(repo.history))
        if args.rescore:
            rows, sequences = retry(args.rescore, known)
            summary.update(rescore_of=str(args.rescore), processed=len(rows))
        else:
            for folder in sorted(base.glob("batch-*")):
                batch, _ = prior_rows(folder)
                known.update(r["accession"] for r in batch)
            limit = 0 if args.check else args.limit
            if args.input:
                records = list(local(args.input, known, limit, summary))
                resolver = HostResolver()
            else:
                client = client or NCBI(args.email)
                records = list(discover(client, known, limit=limit, include_sequence=True, stats=summary))
                resolver = HostResolver(client)
            summary.update(processed=len(records))
        if not summary["processed"]:
            return summary
        base.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=base, prefix=".staging-") as tmp:
            stage = Path(tmp)
            if not args.rescore:
                rows, sequences = prepare(records, resolver, repo, args.threads, summary["utc"], stage)
            panel = None
            if cutoff and sequences:
                panel = Panel(repo)
                comparator = align.Comparator(threads=args.threads)
                try:
                    for key, seq in sequences.items():
                        rows[key].update(panel.measure(seq, comparator, cutoff),
                                         threshold_pct=args.genus_identity)
                finally:
                    comparator.close()
            target = base / (("rescore-" if args.rescore else "batch-") + now.strftime("%Y%m%dT%H%M%S%fZ"))
            save_batch(stage, rows, sequences, summary, panel)
            stage.rename(target)
            if args.record_out:
                summary["recorded_out"] = record_exclusions(repo, target, summary)
                save_json(target / "summary.json", summary)
            return dict(summary, output=str(target))
