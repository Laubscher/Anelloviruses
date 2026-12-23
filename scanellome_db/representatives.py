"""Retain previous representatives and append new records."""

from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import timedelta
from pathlib import Path
from threading import Lock
from time import monotonic
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from .acquisition import require as check
from .config import locked, save_json, source_fingerprint
from .core import (
    accession,
    digest,
    inventory,
    read_fasta,
    read_ictv,
    write_tsv,
    write_fasta as plain_fasta,
)
from .ictv_representatives import reviewed_terminal_alert
from .metadata import annotated_records, database_records, fields, previous, version
from .mirror_catalog import require_publishable
from .policy import CurationPolicy
from .representative_review import fasta_bytes, load_review
from .terminal_qc import screen, selected_alerts


def make_aligner():
    import io
    from Bio import Align
    from Bio.Align import substitution_matrices

    matrix = """\
  A T G C S W R Y K M B V H D N
A 1 -2 -2 -2 -2 -1 -1 -2 -2 -1 -2 -1 -1 -1 -1
T -2 1 -2 -2 -2 -1 -2 -1 -1 -2 -1 -2 -1 -1 -1
G -2 -2 1 -2 -1 -2 -1 -2 -1 -2 -1 -1 -2 -1 -1
C -2 -2 -2 1 -1 -2 -2 -1 -2 -1 -1 -1 -1 -2 -1
S -2 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1
W -1 -1 -2 -2 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
R -1 -2 -1 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1
Y -2 -1 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1
K -2 -1 -1 -2 -1 -1 -1 -1 -1 -2 -1 -1 -1 -1 -1
M -1 -2 -2 -1 -1 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1
B -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
V -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
H -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
D -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
N -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
"""
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.read(io.StringIO(matrix))
    aligner.open_gap_score = -2.5
    aligner.extend_gap_score = -2.5
    aligner.mode = "global"
    return aligner


def identity(alignment):
    points = (
        list(zip(*alignment.coordinates))
        if hasattr(alignment, "coordinates")
        else alignment.path
    )
    matches = columns = 0
    for (a, b), (c, d) in zip(points, points[1:]):
        x, y = int(c - a), int(d - b)
        check(x >= 0 and y >= 0 and (not x or not y or x == y), "Invalid alignment")
        columns += max(x, y)
        if x and y:
            matches += sum(
                i == j for i, j in zip(alignment.target[a:c], alignment.query[b:d])
            )
    check(columns, "Empty alignment")
    return matches / columns


def write_records(path, records):
    plain_fasta(path, records.values())


class CrossSpeciesCluster(ValueError):
    def __init__(self, pairs):
        self.pairs = pairs
        super().__init__("Cross-species cluster requires review - " + " / ".join(pairs[0]))


def cluster_map(path, expected, leaders):
    """Validate cluster membership and reject clusters spanning species."""
    links, conflicts = {}, []
    for block in path.read_text().split(">Cluster ")[1:]:
        members, stars = [], []
        for line in block.strip().splitlines()[1:]:
            acc = line.partition(">")[2].partition(",")[0].partition("...")[0]
            check(
                acc in expected and acc not in links,
                "Unknown or duplicate cluster member - " + acc,
            )
            members.append(acc)
            links[acc] = None
            if line.rstrip().endswith(" *"):
                stars.append(acc)
        check(
            len(stars) == 1 and stars[0] in leaders,
            "Invalid cluster representative",
        )
        rep = stars[0]
        for acc in members:
            if fields(expected[acc][0])["SPECIES"] != fields(expected[rep][0])["SPECIES"]:
                conflicts.append((acc, rep))
            links[acc] = rep
    check(
        set(links) == set(expected) and set(links.values()) == set(leaders),
        "Incomplete clustering output",
    )
    if conflicts:
        raise CrossSpeciesCluster(conflicts)
    return links


def cluster(records, threshold, work, label, tool, *, protected=None, audit=None):
    """Run each CD-HIT pass with one thread for reproducibility."""
    step = {
        "new91": "1/3 - new sequences",
        "old92": "2/3 - against protected representatives",
        "new92": "3/3 - final selection",
    }.get(label, label)
    title = f"CD-HIT {step} at {threshold:.0%}"
    if not records:
        print(f"{title} - skipped, no input sequences", flush=True)
        return {}, {}
    started = monotonic()
    if protected is not None and not protected:
        print(f"{title} - skipped, no protected representatives", flush=True)
        return dict(records), {}
    print(f"{title} - input {len(records)}", flush=True)
    try:
        chosen, links = _cluster_pass(records, threshold, work, label, tool, protected)
    except CrossSpeciesCluster as exc:
        if audit is None:
            raise
        print(f"::warning::{title} - rejected {len(exc.pairs)} cross-species links. "
              "Repeating this pass per species. See cluster_conflicts.tsv.", flush=True)
        joined = {**(protected or {}), **records}
        for acc, rep in exc.pairs:
            audit.append((label, acc, fields(joined[acc][0])["SPECIES"], rep, fields(joined[rep][0])["SPECIES"]))
        (work / (label + ".out.fa.clstr")).unlink()
        groups, refs = defaultdict(dict), defaultdict(dict)
        for acc, record in records.items():
            groups[fields(record[0])["SPECIES"]][acc] = record
        for acc, record in (protected or {}).items():
            refs[fields(record[0])["SPECIES"]][acc] = record
        chosen, links = {}, {}
        for i, (species, batch) in enumerate(sorted(groups.items())):
            if protected is not None and not refs[species]:
                chosen.update(batch)
                continue
            selected, mapping = _cluster_pass(batch, threshold, work, f"{label}-{i:04}", tool,
                                              refs[species] if protected is not None else None)
            chosen.update(selected)
            links.update(mapping)
        chosen = {acc: record for acc, record in records.items() if acc in chosen}
        check(set(records) == set(chosen) | (links.keys() & records.keys()), "Incomplete species partition")
    elapsed = timedelta(seconds=int(monotonic() - started))
    print(f"{title} - output {len(chosen)} of {len(records)}, elapsed {elapsed}", flush=True)
    return chosen, links


def cluster_passes(uncovered, old, work, tools, audit):
    chosen, link91 = cluster(uncovered, 0.91, work, "new91", tools[0], audit=audit)
    novel, linkold = cluster(
        chosen, 0.92, work, "old92", tools[1], protected=old, audit=audit
    )
    extra, link92 = cluster(novel, 0.92, work, "new92", tools[0], audit=audit)
    return chosen, extra, link91, linkold, link92


def _cluster_pass(records, threshold, work, label, tool, protected):
    source, target = work / (label + ".input.fa"), work / (label + ".out.fa")
    write_records(source, records)
    command = [tool, "-o", str(target), "-c", str(threshold), "-d", "0", "-T", "1"]
    if protected:
        reference = work / (label + ".protected.fa")
        write_records(reference, protected)
        command += [
            "-i",
            str(reference),
            "-i2",
            str(source),
            "-s2",
            "0",
            "-S2",
            "999999",
        ]
    else:
        command += ["-i", str(source)]
    result = subprocess.run(
        command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
        env={k: v for k, v in os.environ.items() if k not in {"GH_TOKEN", "GITHUB_TOKEN", "NCBI_API_KEY"}},
    )
    check(result.returncode == 0, f"CD-HIT failed ({label}) - {result.stdout[-2000:]}")
    chosen = annotated_records(target) if target.stat().st_size else {}
    check(
        all(records.get(a) == record for a, record in chosen.items()),
        "CD-HIT changed a record",
    )
    expected = (
        records
        if protected is None
        else {**protected, **{a: r for a, r in records.items() if a not in chosen}}
    )
    leaders = chosen if protected is None else protected
    links = cluster_map(Path(str(target) + ".clstr"), expected, leaders)
    return chosen, links


class _CoverageProgress:
    def __init__(self, total):
        self.total = total
        self.finished = self.covered = self.pairs = self.alignments = 0
        self.lock = Lock()
        self.started = self.next_report = monotonic()
        self.update()

    def update(self, *, pairs=0, alignments=0, score=None):
        with self.lock:
            self.pairs += pairs
            self.alignments += alignments
            if score is not None:
                self.finished += 1
                self.covered += int(score >= 0.91)
            now = monotonic()
            milestone = score is not None and self.finished % 500 == 0
            if self.finished < self.total and not milestone and now < self.next_report:
                return
            self.next_report = now + 30
            elapsed = timedelta(seconds=int(now - self.started))
            print(
                f"Representative comparisons (91%) - {self.finished}/{self.total} sequences, "
                f"{self.total - self.finished} remaining, {self.covered} covered, "
                f"{self.finished - self.covered} for clustering, "
                f"{self.pairs} pairs checked, {self.alignments} alignments, elapsed {elapsed}",
                flush=True,
            )


def coverage(candidates, historical, *, threads=1, threshold_only=False):
    """Check global nucleotide identity against prior representatives of the same species."""
    if threshold_only:
        try:
            from edlib import align as edit_distance
        except ImportError:
            threshold_only = False
    refs = defaultdict(list)
    for acc, (header, seq) in historical.items():
        refs[fields(header)["SPECIES"]].append((acc, seq))
    if threads < 1:
        raise ValueError("Expected a positive thread count")
    progress = _CoverageProgress(len(candidates))

    def compare(item):
        acc, (header, seq) = item
        aligner = make_aligner()
        best = (0.0, "")
        for ref, sequence in refs[fields(header)["SPECIES"]]:
            # At most one match per column.
            if min(len(seq), len(sequence)) / max(len(seq), len(sequence)) < 0.91:
                progress.update(pairs=1)
                continue
            if threshold_only:
                # At 91% identity, edits <= 0.09 * columns and 1.91 * columns <= total bases.
                limit = 9 * (len(seq) + len(sequence)) // 191
                if edit_distance(sequence, seq, k=limit)["editDistance"] < 0:
                    progress.update(pairs=1)
                    continue
            score = identity(aligner.align(sequence, seq)[0])
            progress.update(pairs=1, alignments=1)
            if score > best[0]:
                best = score, ref
            if score >= 0.91:
                break
        progress.update(score=best[0])
        return acc, best

    if threads == 1:
        return dict(map(compare, candidates.items()))
    with ThreadPoolExecutor(max_workers=threads) as pool:
        return dict(pool.map(compare, candidates.items()))


def _verify_reassigned(uncovered, reassigned, extra, link91, linkold, link92):
    """Resolve CD-HIT links with insufficient global coverage in a changed cluster."""
    result = {}
    aligner = make_aligner()
    for key in sorted(reassigned & uncovered.keys(), key=lambda k: (-len(uncovered[k][1]), k)):
        if key in extra:
            continue
        header, sequence = uncovered[key]
        species = fields(header)["SPECIES"]
        leader = link91[key]
        # Every protected reference already failed 91% global identity in coverage().
        # Test the proposed new leader first, then any other new representative.
        proposed = None if leader in linkold else link92[leader]
        for other in sorted(extra, key=lambda candidate: (candidate != proposed, candidate)):
            other_header, reference = extra[other]
            if fields(other_header)["SPECIES"] != species:
                continue
            if identity(aligner.align(reference, sequence)[0]) >= 0.91:
                result[key] = other
                break
        else:
            extra[key] = uncovered[key]
            result[key] = key
    return result


def build_representatives(
    repo,
    genus,
    output,
    *,
    release,
    previous_fasta=None,
    baseline=None,
    accessions=None,
    threads=1,
    cdhit="cd-hit-est",
    cdhit2d="cd-hit-est-2d",
    preview=False,
    qc_only=False,
    candidate_mode=False,
    held_accessions=(),
    bootstrap_review=False,
    approved_accessions=(),
    metadata_history=None,
    waiting_members=frozenset(),
    returning_representatives=frozenset(),
    exemplar_promotions=None,
    previous_links=None,
):
    """Export ALL and representatives to a new directory."""
    out = repo.output(output)
    old_path = previous(repo, genus, previous_fasta, before=release)
    version(release)
    if not candidate_mode:
        check(
            version(release) > version(old_path.stem[len(genus) + 1 :]),
            "The new version must be later than the baseline",
        )
    tools = [shutil.which(exe) for exe in (cdhit, cdhit2d)]
    check(qc_only or all(tools), "Install cd-hit-est and cd-hit-est-2d")
    check(
        not (baseline and accessions is not None), "Choose --baseline or --accessions"
    )
    with locked(repo.src, shared=True):
        fingerprint = source_fingerprint(repo.src)
        metadata_hash = repo.metadata_fingerprint()
        old_bytes = old_path.read_bytes()
        prior_hash = hashlib.sha256(old_bytes).hexdigest()
        old = annotated_records(old_path, ictv=read_ictv(repo.src))
        repaired = {
            accession(h) for h, _ in read_fasta(old_path) if h != old[accession(h)][0]
        }
        if repaired and not preview:
            lines = old_bytes.decode("utf-8-sig").splitlines(keepends=True)
            for i, line in enumerate(lines):
                if line.startswith(">") and accession(line) in repaired:
                    ending = (
                        "\r\n"
                        if line.endswith("\r\n")
                        else "\n"
                        if line.endswith("\n")
                        else ""
                    )
                    lines[i] = ">" + old[accession(line)][0] + ending
            old_bytes = "".join(lines).encode("utf-8")
        preview_labels = {} if preview or candidate_mode else None
        current, annotations = database_records(
            repo, genus, old if metadata_history is None else metadata_history, preview_labels=preview_labels
        )
        check(
            all(fields(h)["GENUS"] == genus for h, _ in old.values()),
            "Unexpected genus in previous release",
        )
        historical_review = [
            (a, "legacy_only" if a not in current else "changed_record")
            for a, r in old.items()
            if current.get(a) != r
        ]
        historical_review += [
            (
                a,
                "missing_ictv_lookup_only"
                if preview
                else "missing_ictv_completed_from_lookup",
            )
            for a in sorted(repaired)
        ]
        if preview:
            historical_review += [
                (acc, "legacy_filename")
                for acc, path, *_ in annotations
                if Path(path).name.split(".")[0] != acc
            ]
        policy = CurationPolicy.load(repo.curation)
        excluded = inventory(repo.src)[3] | policy.rules.keys() | set(held_accessions)
        explicitly_removed = set()
        if candidate_mode and not bootstrap_review:
            explicitly_removed = {a for a in old if policy.rules.get(a, (None,))[0] == "excluded"}
            old = {a: r for a, r in old.items() if a not in explicitly_removed}
            old_bytes = fasta_bytes(old)
            historical_review.extend((a, "manual_exclusion") for a in sorted(explicitly_removed))
            excluded = set(excluded) - old.keys()
        conflicts = sorted((set(current) | set(old)) & excluded)
        prior_ids = set(old) | explicitly_removed
        review = None if candidate_mode and not bootstrap_review else load_review(repo, genus, release, prior_hash, current, old, conflicts)
        cached = review is not None and review.scores is not None
        if review:
            check(not baseline and accessions is None, "A reviewed release defines its own scope")
            check(repo.fasta.resolve() not in (out, *out.parents), "Keep review outputs outside FASTA")
            old = review.protected
            old_bytes = fasta_bytes(old)
            historical_review.extend(
                (a, "reviewed_withdrawal") for a in sorted(prior_ids - old.keys())
            )
            historical_review.extend(
                (a, "review_only_in_ALL") for a in review.plan["flagged_all_only"]
            )
            print(f"{genus} {release} - reviewed candidate only, no publication", flush=True)
        elif conflicts and not preview and not qc_only and not candidate_mode:
            raise ValueError(
                "Excluded or deferred accessions require review - "
                + ", ".join(conflicts)
            )
        # The ALL download also includes records outside the clustering selection.
        require_publishable(current.keys() | old.keys())
        if cached:
            selected = set(review.scores)
            scope = "reviewed_accessions"
        elif baseline:
            earlier = annotated_records(baseline, ictv=read_ictv(repo.src))
            selected = {a for a, r in current.items() if earlier.get(a) != r}
            scope = "changed_since_baseline"
        elif accessions is not None:
            selected = set(accessions)
            check(
                selected <= current.keys(),
                "Requested accession missing from database",
            )
            scope = "explicit_accessions"
        else:
            selected = set(current) - set(old)
            scope = "all_nonrepresentative_records"
        # Retain historical records except for verified, explicit withdrawals.
        candidates = {a: current[a] for a in sorted(selected - old.keys() - excluded)}
        print(
            f"{genus} - {len(current)} records, {len(old)} protected representatives, {len(candidates)} candidates",
            flush=True,
        )
        check(threads >= 1, "Expected a positive thread count")
        out.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(
            dir=out.parent, prefix=".representatives-"
        ) as tmp:
            work = Path(tmp)
            stage = work / "export"
            stage.mkdir()
            targets = None
            if candidate_mode and not bootstrap_review and not qc_only:
                targets = candidates.keys() - set(approved_accessions)
            qc = screen(stage, current, old, excluded, candidates, threads, targets)
            save_json(stage / "precluster_summary.json", qc)
            candidate_holds = set()
            if candidate_mode and not bootstrap_review:
                with (stage / "precluster_review.tsv").open(newline="") as stream:
                    approved = set(approved_accessions)
                    flagged = [
                        row for row in csv.DictReader(stream, delimiter="\t")
                        if row["source"] == "candidate" and row["accession"] in candidates
                        and row["accession"] not in approved
                        and not reviewed_terminal_alert(
                            row, candidates[row["accession"]], exemplar_promotions
                        )
                    ]
                candidate_holds = {row["accession"] for row in flagged}
                candidates = {a: r for a, r in candidates.items() if a not in candidate_holds}
                excluded = set(excluded) | candidate_holds
                write_tsv(stage / "candidate_holds.tsv", ["accession", "reason"], [(row["accession"], row["status"]) for row in flagged])
            elif candidate_mode:
                write_tsv(stage / "candidate_holds.tsv", ["accession", "reason"], [])
            if qc_only:
                check(
                    source_fingerprint(repo.src) == fingerprint
                    and digest(old_path) == prior_hash
                    and repo.metadata_fingerprint() == metadata_hash,
                    "Inputs changed during pre-cluster QC",
                )
                check(not os.path.lexists(out), "Output path appeared during QC")
                stage.rename(out)
                print(f"QC only. Results in {out}", flush=True)
                return qc
            if returning_representatives:
                check(candidate_mode and not cached, "Start revisions require candidate mode")
                for key in sorted(returning_representatives):
                    if key in candidates:
                        old[key] = candidates.pop(key)
                old_bytes = fasta_bytes(old)
            displaced, preferred = set(), {}
            if exemplar_promotions:
                check(candidate_mode and not cached and not bootstrap_review, "Exemplars require candidate mode")
                for key, former in sorted(exemplar_promotions.items()):
                    if key not in candidates:
                        continue  # QC and explicit holds take precedence.
                    preferred[key] = candidates.pop(key)
                    if former:
                        check(former in old and former in current, "Missing protected representative " + former)
                        candidates[former] = current[former]
                        del old[former]
                        displaced.add(former)
                old.update(preferred)
                old_bytes = fasta_bytes(old)
            if cached:
                check(candidates.keys() == review.scores.keys(), "Review candidate set changed")
                scores = review.scores
                print(f"Representative comparisons (91%) - reused verified results for {len(scores)} sequences", flush=True)
            else:
                references = {**preferred, **old} if preferred else old
                scores = coverage(candidates, references, threads=threads, threshold_only=candidate_mode)
            uncovered = {a: r for a, r in candidates.items() if scores[a][0] < 0.91}
            audit = [] if candidate_mode and not bootstrap_review else None
            chosen, extra, link91, linkold, link92 = cluster_passes(uncovered, old, work, tools, audit)
            reassigned = displaced | {k for k, rep in (previous_links or {}).items() if rep in displaced}
            verified = _verify_reassigned(uncovered, reassigned, extra, link91, linkold, link92) if reassigned else {}
            if audit:
                write_tsv(stage / "cluster_conflicts.tsv", ["pass", "accession", "species",
                          "rejected_representative", "representative_species"], audit)
            final = {**old, **extra}
            check(not set(old) & set(extra), "Previous representative replaced")
            check(
                {fields(h)["SPECIES"] for a, (h, _) in current.items() if not candidate_mode or (a not in excluded and a not in waiting_members)}
                <= {fields(h)["SPECIES"] for h, _ in final.values()},
                "Species without a representative",
            )
            if review:
                check(not (set(final) & excluded), "Excluded representative in export")
                write_tsv(
                    stage / "review_decisions.tsv",
                    ["accession", "decision", "reason"],
                    [(a, action, reason)
                     for action in ("remove_previous", "flagged_all_only", "withdrawn_candidates")
                     for a, reason in review.plan.get(action, {}).items()]
                    + [(a, "protect_from_all", "curation") for a in review.plan["protect_from_all"]],
                )
                shutil.copyfile(review.path, stage / "review.json")
            if preview:
                write_tsv(
                    stage / "missing_ictv.tsv",
                    ["group", "species", "archived_label"],
                    [
                        (g, sp, label)
                        for (g, sp), label in sorted(preview_labels.items())
                    ],
                )
                write_tsv(
                    stage / "exclusion_conflicts.tsv",
                    ["accession", "in_previous", "in_database"],
                    [(a, a in old, a in current) for a in conflicts],
                )
                target = stage / "representatives.preview.fasta"
            else:
                write_records(stage / f"{genus}_ALL_{release}.fasta", current)
                target = stage / f"{genus}_{release}.fasta"
            with target.open("xb") as stream:
                stream.write(old_bytes)
                if extra and not old_bytes.endswith(b"\n"):
                    stream.write(b"\n")
                for header, seq in extra.values():
                    stream.write(f">{header}\n{seq}\n".encode("ascii"))
            exported = annotated_records(
                target, ictv=read_ictv(repo.src) if preview else None
            )
            removed = prior_ids - exported.keys()
            added = exported.keys() - prior_ids
            retained = len(prior_ids) - len(removed)
            check(
                removed == (set(review.plan["remove_previous"]) if review else explicitly_removed | (displaced - exported.keys()))
                and target.read_bytes().startswith(old_bytes)
                and list(exported.items()) == list(final.items()),
                "Previous representatives changed or export order differs",
            )
            decisions = []
            for acc in candidates:
                score, ref = scores[acc]
                if score >= 0.91:
                    destination, why = ref, "covered_91"
                elif acc in verified:
                    destination = verified[acc]
                    why = "new_representative" if destination == acc else "new_cluster"
                else:
                    leader = link91[acc]
                    destination = (
                        linkold[leader] if leader in linkold else link92[leader]
                    )
                    why = "previous_priority_92" if leader in linkold else "new_cluster"
                    if destination == acc:
                        why = "new_representative"
                decisions.append(
                    (
                        acc,
                        fields(candidates[acc][0])["SPECIES"],
                        ref,
                        f"{score * 100:.8f}" if ref else "",
                        destination,
                        why,
                    )
                )
            summary = dict(
                genus=genus,
                all_sequences=len(current),
                screened_sequences=len(candidates),
                precluster_records=qc["records"],
                precluster_terminal_alerts=qc["terminal_alerts"],
                flagged_representatives=selected_alerts(stage, exported, current),
                precluster_alerts=qc["alerts"],
                precluster_insufficient_peers=qc["counts"].get("insufficient_peers", 0),
                previous_representatives=len(prior_ids),
                uncovered_at_91=len(uncovered),
                new_clusters_at_91=len(chosen),
                final_representatives=len(final),
                added_representatives=len(added),
                removed_representatives=len(removed),
            )
            if review:
                summary.update(
                    status="review_only",
                    historical_retained=retained,
                    protected_from_all=len(old) - retained,
                    flagged_all_only=len(review.plan["flagged_all_only"]),
                    coverage_reused=cached,
                )
            if audit:
                summary["rejected_cross_species_links"] = len(audit)
            if candidate_mode:
                summary.update(candidate=True, held_new_sequences=len(candidate_holds), eligible_sequences=len(set(current) - excluded))
            if preview:
                summary.update(
                    preview=True,
                    exclusion_conflicts=len(conflicts),
                    missing_ictv_labels=len(preview_labels),
                )
            write_tsv(stage / "summary.tsv", list(summary), [list(summary.values())])
            write_tsv(
                stage / "decisions.tsv",
                [
                    "accession",
                    "species",
                    "previous_reference",
                    "identity_percent",
                    "final_representative",
                    "decision",
                ],
                decisions,
            )
            write_tsv(
                stage / "historical_review.tsv",
                ["accession", "issue"],
                historical_review,
            )
            write_tsv(
                stage / "annotations.tsv",
                ["accession", "source", "host_source", "genotype"],
                annotations,
            )
            write_tsv(
                stage / "representative_changes.tsv",
                ["accession", "action"],
                [(a, "removed") for a in sorted(removed)]
                + [(a, "added") for a in exported if a in added],
            )
            (stage / "clusters").mkdir()
            for path in work.glob("*.clstr"):
                shutil.copyfile(path, stage / "clusters" / path.name)
            save_json(
                stage / "run.json",
                dict(
                    schema="scanellome-representatives-v1",
                    genus=genus,
                    version=release,
                    previous=str(old_path),
                    previous_sha256=prior_hash,
                    preview=preview,
                    candidate_mode=candidate_mode,
                    review_sha256=review.checksum if review else None,
                    precluster_qc=qc,
                    repaired_legacy_headers=[] if preview else sorted(repaired),
                    baseline_sha256=digest(baseline) if baseline else None,
                    candidate_accessions=sorted(candidates),
                    source_sha256=fingerprint,
                    metadata_sha256=metadata_hash,
                    summary=summary,
                    scope=scope,
                    coverage=(
                        "Verified reviewed coverage at 91%, global aligned columns"
                        if cached else "Biopython 1.85 global megablast; identical symbols / alignment columns >=91%"
                    ),
                    clustering="CD-HIT-EST 91%; CD-HIT-EST-2D 92% against fixed historical records; new-only 92%",
                    cd_hit_threads=1,
                    coverage_threads=0 if cached else threads,
                    tools={Path(t).name: digest(Path(t)) for t in tools},
                ),
            )
            if review:
                review.verify(exported)
                check(digest(stage / "review.json") == review.checksum, "Review copy changed")
                if not preview:
                    check(digest(stage / f"{genus}_ALL_{release}.fasta") == review.plan["all_sha256"],
                          "ALL export differs from the reviewed snapshot")
                heading, filename = "Review only - no publication", "REVIEW.md"
            elif preview:
                heading, filename = "Test only - no publication", "PREVIEW.md"
            else:
                heading, filename = "", "prerelease.md"
            (stage / filename).write_text(
                (heading + "\n\n" if heading else "") + f"{genus} {release}\n\n"
                f"{len(final)} representatives, {len(added)} added, {len(removed)} removed.\n"
                f"{retained} of {len(prior_ids)} previous representatives retained.\n"
                f"Source records - {len(current)}.\n"
                f"Pre-cluster QC flagged {qc['alerts']} records. See precluster_review.tsv.\n",
                encoding="utf-8",
            )
            check(
                source_fingerprint(repo.src) == fingerprint
                and digest(old_path) == prior_hash
                and repo.metadata_fingerprint() == metadata_hash,
                "Inputs changed during clustering",
            )
            check(
                not os.path.lexists(out),
                "Output directory appeared during processing",
            )
            stage.rename(out)
    print(f"{genus} - {len(final)} representatives, {retained} retained. Results in {out}", flush=True)
    return summary
