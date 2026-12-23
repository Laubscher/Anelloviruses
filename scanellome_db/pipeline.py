"""Classify sequences with sequential assignments and parallel pairwise comparisons."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import os
import json
import shutil
import shlex
from .acquisition import load_snapshot, stamp, require
from .align import Comparator, METHOD
from .classify import References, Classifier
from .config import GENERA, UNCLASSIFIED, locked, save_json, source_fingerprint
from .core import (
    accession,
    digest,
    extract_orfs,
    ictv_status,
    inventory,
    read_ictv,
    validate_extraction,
    SPECIES_BOUNDARY,
    InvalidORF1,
    write_fasta,
    write_tsv,
)
from .metadata import SPECIES_METADATA, accession_filename, annotation, prior
from .policy import CurationPolicy
from .reference_check import check_references, reference_minimum
from .reference_decisions import ReferenceFlags, accepted_references, matches_reference

SHEET = ["genus", "accession", "status", "reason"]


def _minima(raw, genus, rows):
    """Select only the active rows, including any reassessed quarantine entries."""
    saved = raw["files"][genus].get("minimum_by_accession")
    if saved is None:
        return {}
    return {accession(header): saved[accession(header)] for header, _ in rows}


def screen(repo, work, folder, ledger, threads, policy, *, orf1=False, keep=False, partial=None,
           snapshot=None):
    passing = []
    for genus, rows in work.items():
        if not rows:
            continue
        minima = _minima(snapshot, genus, rows) if snapshot is not None else {}
        dest = folder / genus
        dest.mkdir(parents=True)
        if orf1:
            unique, issues = [], []
            for header, seq in rows:
                try:
                    validate_extraction(seq, header, minimum=minima.get(accession(header), 1800))
                except InvalidORF1 as exc:
                    issues.append((accession(header), "invalid_orf1: " + str(exc), 0))
                else:
                    unique.append((accession(header), seq))
            write_fasta(dest / "ORF1_candidates.fasta", unique)
        else:
            options = {"minimum_by_accession": minima} if minima else {}
            unique, issues = extract_orfs(rows, repo.src, dest, threads=threads, **options)
        ids = {accession(h): h for h, _ in rows}
        require(
            Counter([a for a, _ in unique] + [a for a, _, _ in issues])
            == Counter(ids.keys()),
            "Incomplete ORF inventory for " + genus,
        )
        for acc, reason, _ in issues:
            key = ids[acc]
            status = "processed" if reason == "no_complete_ORF" else "review"
            if partial and key in partial and status == "processed":
                status, reason = "review", partial[key] + "+" + reason
            ledger.append((genus, key, status, reason))
        for acc, seq in unique:
            reasons = policy.quality(seq)
            if reasons:
                key = ids[acc]
                status = "excluded" if "ambiguity_over_0.5pct" in reasons else "review"
                if partial is not None and (key in partial or seq.startswith("ACG")):
                    status = "review"
                    if key in partial:
                        reasons = [partial[key], *reasons]
                ledger.append((genus, key, status, "+".join(reasons)))
            else:
                passing.append((acc, seq, genus, ids[acc]))
        if not keep:
            shutil.rmtree(dest / "orf_work", ignore_errors=True)
    return passing


def prepare_inputs(repo, snapshot, output, threads):
    policy = CurationPolicy.load(repo.curation)
    with locked(repo.src, shared=True):
        raw, work, ledger = load_snapshot(repo, snapshot, policy, reassess_partial=True)
        output.mkdir()
        initial = len(ledger)
        passing = screen(repo, work, output / "orf", ledger, threads, policy, orf1=raw.get("orf1", False),
                         partial=raw.get("reassessed", {}), snapshot=raw)
        decisions = ledger[initial:]
        save_json(output / "screen.json", dict(
            input_sha256=digest(snapshot / "snapshot.json"), passing=passing, decisions=decisions))
        print(f"ORF1 screening complete - {len(passing)} eligible, {len(decisions)} other decisions", flush=True)


def _screened_inputs(prepared, snapshot, work, ledger, reports, raw):
    saved = json.loads((prepared / "screen.json").read_bytes())
    require(saved["input_sha256"] == digest(Path(snapshot) / "snapshot.json"),
            "Prepared inputs do not match the snapshot")
    passing = [tuple(row) for row in saved["passing"]]
    decisions = [tuple(row) for row in saved["decisions"]]
    expected = Counter((g, k) for g, rows in work.items() for k, _ in rows)
    actual = Counter((g, k) for a, seq, g, k in passing)
    actual.update((g, k) for g, k, _, _ in decisions)
    require(expected == actual and all(accession(k) == a for a, seq, g, k in passing),
            "Prepared inputs differ from the current work list")
    for acc, sequence, genus, header in passing:
        minimum = raw["files"][genus].get("minimum_by_accession", {}).get(acc, 1800)
        validate_extraction(sequence, header, minimum=minimum)
    if (prepared / "orf").exists():
        shutil.copytree(prepared / "orf", reports / "orf")
    ledger.extend(decisions)
    return passing


def reference_flags(repo, refs, raw, policy):
    signals = (
        {}
        if repo.history.name == "accessions.tsv"
        else {a: {"AC_list"} for a in inventory(repo.src)[3]}
    )
    for genus in raw["genera"]:
        for label in ("patent", "synthetic"):
            for key in raw["searches"][genus][label]["ids"]:
                signals.setdefault(accession(key), set()).add(label)
    for acc, (_, reason) in policy.rules.items():
        signals.setdefault(acc, set()).add(reason)
    flagged = {}
    decisions = accepted_references(repo)
    minimum = reference_minimum(repo.src)
    verified = set()
    buckets = [(root, entries, True) for root, entries in refs.by_root.items()]
    buckets += [(root, entries, False) for groups in refs.groups.values()
                for root, entries in groups.items()]
    for root, entries, species in buckets:
        for label, acc, seq in entries:
            if acc in decisions:
                row = decisions[acc]
                # A group alias must refer to the same sequence in the same database.
                # Any conflicting copy invalidates the exception across both roles.
                if (not matches_reference(row, root, seq)
                        or (species and Path(row["source"]).parts[1] != label)):
                    del decisions[acc]
                elif species:
                    verified.add(acc)
            reasons = set(signals.get(acc, ()))
            if set(seq) - set("ACGT"):
                reasons.update(policy.quality(seq))
            if len(seq) < minimum(acc, seq) or seq[:3] not in ("ATG", "ACG"):
                reasons.add("historical_boundary_warning")
            if reasons:
                flagged.setdefault(acc, set()).update(reasons)
    accepted = {acc: row for acc, row in decisions.items()
                if acc in verified and acc not in signals and flagged.get(acc) == {row["reason"]}}
    return ReferenceFlags(flagged, accepted)


def classify_batch(
    repo, passing, refs, compare, statuses, flags, raw, stage, reports, ledger,
    *, quality_gate=None, previous_by_genus=None, revision_paths=None, recheck=None, auto_policy=None,
    guide_threads=None,
):
    if isinstance(flags, ReferenceFlags):
        flags.write(reports / "reference_flags.tsv")
        blocking = flags.blocking
    else:
        blocking = set(flags)
    previous_by_genus = previous_by_genus or {}
    species_meta = {g: prior(repo, g, previous_by_genus.get(g))[2] for g in refs.genera}
    ictv = {species: str(status).lower() for species, status in statuses.items()}
    classifier = Classifier(refs, compare, statuses)
    classifier.exhaustive_groups = quality_gate is not None
    if guide_threads and classifier.exhaustive_groups:
        from .screening.group_guide import GroupGuide
        classifier.group_guide = GroupGuide()
        classifier.group_guide.plan(refs, passing, blocking, reports, guide_threads)
    accepted, routing, matches, traced, proposals = [], {}, {}, {}, {}
    changes, start_log = {}, {}
    if auto_policy is not None:
        from .auto_start import resolve_start
        from .start_alerts import known_starts
        exceptions = known_starts(repo.root)
    pending = sorted(passing)
    pass_id = 0
    while pending:
        pass_id += 1
        unresolved, added = [], 0
        print(f"Classification - pass={pass_id} records={len(pending)}", flush=True)
        for i, (acc, seq, g, key) in enumerate(pending, 1):
            if i > 1 and (i - 1) % 100 == 0:
                print(f"Classified {i - 1}/{len(pending)}", flush=True)
            try:
                result = classifier.decide(acc, seq, g)
                if auto_policy is not None and seq.startswith("ACG"):
                    result, revised, why = resolve_start(
                        classifier, result, acc, seq, g, auto_policy, exceptions, start_log,
                        minimum=raw["files"][g].get("minimum_by_accession", {}).get(acc, 1800))
                    if why:
                        ledger.append((g, key, "review", why))
                        routing[acc] = (key, g, "", pass_id, why, "")
                        classifier.forget(acc)
                        continue
                    if revised != seq:
                        changes[acc] = revised
                        seq = revised
                hits, sp, decision, sources, steps = result
            except (InvalidORF1, ValueError) as exc:
                if quality_gate is None:
                    raise
                ledger.append((g, key, "review", "classification_error: " + str(exc)))
                routing[acc] = (key, g, "", pass_id, "classification_error", "")
                classifier.forget(acc)
                continue
            dest = refs.species_genus[sp] if sp else ""
            routing[acc] = (key, g, dest, pass_id, decision, ";".join(steps))
            matches[acc] = [
                (
                    key,
                    s,
                    hit[1],
                    "%.8f" % hit[0],
                    hit[2],
                    hit[3],
                    ictv_status(s, statuses),
                )
                for s, hit in sorted(hits.items())
                if hit[0] >= SPECIES_BOUNDARY
            ]
            if quality_gate is not None and sum(h[0] > SPECIES_BOUNDARY for h in hits.values()) > 1:
                routing[acc] = (key, g, "", pass_id, "multiple_species", ";".join(steps))
                ledger.append((g, key, "review", "multiple_species"))
                classifier.forget(acc)
                continue
            if decision != "single_species" and sp:
                command = (
                    shlex.join(
                        [
                            "python",
                            "-m",
                            "scanellome_db",
                            "merge",
                            dest,
                            "--repo",
                            ".",
                            "--from",
                            *sources,
                            "--into",
                            sp,
                        ]
                    )
                    if sources
                    else ""
                )
                proposals[acc] = (key, decision, sp, ";".join(sources), command)
            group_refs = set()
            traced[acc] = []
            for genus, group in classifier.group_cache.get(acc, {}).items():
                for root, hit in sorted(group.items()):
                    group_refs.add(hit[1])
                    traced[acc].append((key, genus, root, hit[1], "%.8f" % hit[0]))
            if decision != "single_species":
                unresolved.append((acc, seq, g, key))
                continue
            ref = hits[sp][1]
            db = refs.species_path[sp].parent.name
            host = raw["files"][g]["hosts"][key]
            reasons = []
            filename = accession_filename(repo, acc, host)
            if filename is None:
                reasons.append("host_code_unverified")
            if revision_paths is not None and (not filename or
                    refs.species_path[sp] / filename != revision_paths[acc]):
                reasons.append("start_revision_assignment_changed")
            if dest != g and g != UNCLASSIFIED:
                # Record a single known destination for the next collection.
                # A second disagreement goes back to the cross-genus queue.
                reasons.append("other_genus" if acc in raw.get("genus_queue", {})
                               else "other_genus=" + dest)
            if ref in blocking:
                reasons.append("reference_review=" + ref)
            if group_refs & blocking:
                reasons.append(
                    "group_reference_review="
                    + ",".join(sorted(group_refs & blocking))
                )
            if dest == g or g == UNCLASSIFIED:
                _, issue = annotation(
                    dict(genus=dest, database=db, species=sp, accession=acc, host=host),
                    species_meta[dest],
                    ictv,
                )
                if issue:
                    reasons.append(issue)
            if recheck is not None and dest == g:
                recheck[acc] = dict(species=sp, reference=ref)
                if host == "":
                    # A missing host must be selected and checked at approval.
                    reasons = [r for r in reasons if r not in {"host_code_unverified", "host_unverified"}]
            if reasons:
                ledger.append((g, key, "deferred", "+".join(reasons)))
            elif quality_gate is not None and not (
                quality := quality_gate.evaluate(acc, seq, sp)
            ).accepted:
                ledger.append((g, key, "review", "candidate_qc:" + quality.status))
            elif recheck is not None:
                ledger.append((g, key, "review", "ready_for_validation"))
            else:
                rel = Path("src") / db / sp / filename
                require(
                    (repo.root / rel.parent).resolve() == refs.species_path[sp]
                    and (not os.path.lexists(repo.root / rel) if revision_paths is None
                         else revision_paths[acc] == repo.root / rel)
                    and not (stage / rel).exists(),
                    "Candidate path conflict for " + acc,
                )
                path = stage / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                write_fasta(path, [(acc, seq)])
                accepted.append(
                    (acc, dest, db, sp, host, ref, pass_id, "%.8f" % hits[sp][0], key)
                )
                ledger.append((g, key, "candidate", decision))
                refs.add(sp, acc, seq)
                added += 1
            classifier.forget(acc)
        if not added:
            for a, _, genus, key in unresolved:
                ledger.append((genus, key, "review", routing[a][4]))
            break
        pending = unresolved
    if getattr(classifier, "group_guide", None) is not None:
        classifier.group_guide.save(reports)
    if auto_policy is not None:
        from .auto_start import record_changes
        record_changes(reports, passing, start_log, changes, ledger)
    write_tsv(
        reports / "classification.tsv",
        [
            "accession",
            "source_genus",
            "target_genus",
            "pass",
            "decision",
            "search_stages",
        ],
        routing.values(),
    )
    write_tsv(
        reports / "matches.tsv",
        [
            "accession",
            "species",
            "reference",
            "identity_percent",
            "identical_columns",
            "max_raw_length",
            "ictv_status",
        ],
        [row for values in matches.values() for row in values],
    )
    write_tsv(
        reports / "proposals.tsv",
        ["accession", "decision", "target_species", "merge_sources", "preview_command"],
        proposals.values(),
    )
    write_tsv(
        reports / "groups.tsv",
        ["accession", "genus", "database", "reference", "identity_percent"],
        [row for values in traced.values() for row in values],
    )
    write_tsv(
        reports / "candidates.tsv",
        [
            "accession",
            "genus",
            "database",
            "species",
            "host",
            "reference",
            "pass",
            "identity_percent",
            "accession_version",
        ],
        accepted,
    )
    if quality_gate is not None:
        quality_gate.write(reports)
    return {row[0] for row in accepted}


def review(
    repo,
    snapshot,
    output,
    *,
    threads=4,
    keep_intermediates=False,
    comparator_factory=Comparator,
    candidate_mode=False,
    previous_by_genus=None,
    held_accessions=(),
    prepared_inputs=None,
    group_phylogeny=False,
):
    """Stage additions and reports without changing the database or registry."""
    require(threads > 0, "Thread count must be positive")
    output = repo.output(output)
    policy = CurationPolicy.load(repo.curation)
    with locked(repo.src, shared=True):
        raw, work, ledger = load_snapshot(repo, snapshot, policy, reassess_partial=candidate_mode,
                                          screened_only=prepared_inputs is not None)
        info = stamp(repo, raw["genera"])
        info.update(
            schema="scanellome-review-v1",
            status="running",
            acc_sha256=digest(repo.history),
        )
        reports, stage = output / "reports", output / "staging"
        reports.mkdir(parents=True)
        (stage / "src").mkdir(parents=True)
        save_json(output / "run.json", info)
        try:
            refs = References(repo.src)
            quality_gate = None
            if candidate_mode:
                from .candidate_quality import CandidateQualityGate, exclude_references
                held = set(policy.rules) | set(held_accessions)
                excluded_refs = exclude_references(refs, held)
                write_tsv(
                    reports / "candidate_reference_exclusions.tsv",
                    ["accession", "reason"],
                    [(acc, policy.rules.get(acc, ("review", "persistent_review"))[1])
                     for acc in sorted(excluded_refs)],
                )
                quality_gate = CandidateQualityGate(refs, held)
            statuses = read_ictv(repo.src)
            write_tsv(
                reports / "ictv_unknown.tsv",
                ["species", "database"],
                [
                    (s, p.parent.name)
                    for s, p in sorted(refs.species_path.items())
                    if ictv_status(s, statuses) == "unknown"
                ],
            )
            ref_check = check_references(
                refs, reports, skip_invalid=True, allow_empty=candidate_mode
            )
            flags = reference_flags(repo, refs, raw, policy)
            if prepared_inputs is None:
                passing = screen(repo, work, reports / "orf", ledger, threads, policy,
                                 orf1=raw.get("orf1", False), keep=keep_intermediates,
                                 partial=raw.get("reassessed", {}) if candidate_mode else None, snapshot=raw)
            else:
                passing = _screened_inputs(prepared_inputs, snapshot, work, ledger, reports, raw)
            screen_info = False
            if candidate_mode:
                from .recombination import reference_snapshot
                baseline = reference_snapshot(refs)
            compare = comparator_factory(threads=threads)
            try:
                batch_decisions = []
                accepted = classify_batch(
                    repo,
                    passing,
                    refs,
                    compare,
                    statuses,
                    flags,
                    raw,
                    stage,
                    reports,
                    batch_decisions,
                    quality_gate=quality_gate,
                    previous_by_genus=previous_by_genus,
                    auto_policy=policy if candidate_mode else None,
                    guide_threads=threads if candidate_mode and group_phylogeny else None,
                )
                ledger.extend(batch_decisions)
                if candidate_mode:
                    from .candidate_review import screen_new
                    screen_info = screen_new(output, passing, raw, baseline, compare, batch_decisions)
            finally:
                compare.close()
            require(
                Counter((g, k) for g, k, _, _ in ledger)
                == Counter(
                    (g, k)
                    for g in raw["genera"]
                    for k in raw["searches"][g]["all"]["ids"]
                ),
                "Incomplete decision log",
            )
            require(
                {p.name.split(".")[0] for p in stage.rglob("*.fasta")} == accepted,
                "Staged additions do not match accepted records",
            )
            require(
                source_fingerprint(repo.src) == info["source_sha256"]
                and repo.metadata_fingerprint() == info["metadata_sha256"],
                "The database changed during processing",
            )
            write_tsv(
                stage / "accessions_added.tsv",
                ["accession"],
                [(a,) for a in sorted(accepted)],
            )
            write_tsv(reports / "decisions.tsv", SHEET, sorted(ledger))
            labels = [
                "skipped",
                "excluded",
                "review",
                "deferred",
                "processed",
                "candidate",
            ]
            for label in labels[1:]:
                write_tsv(
                    reports / (label + ".tsv"),
                    SHEET,
                    sorted(r for r in ledger if r[2] == label),
                )
            summary = []
            for genus in raw["genera"]:
                count = Counter(s for g, _, s, _ in ledger if g == genus)
                summary.append(
                    (genus, sum(count.values()), *(count[k] for k in labels))
                )
            write_tsv(reports / "summary.tsv", ["genus", "hits"] + labels, summary)
            info.update(
                status="prepared",
                input_sha256=digest(Path(snapshot) / "snapshot.json"),
                method=METHOD,
                reference_check=ref_check,
                comparisons=compare.calls,
                outside_group_skips=getattr(compare, "group_skips", 0),
                threads=threads,
                candidate_mode=candidate_mode,
                candidates=len(accepted),
                genus_queue=raw.get("genus_queue", {}),
                metadata_retries=sorted(acc for acc, origin in raw.get("genus_queue", {}).items()
                                        if origin == UNCLASSIFIED and policy.rules.get(acc) == ("deferred", SPECIES_METADATA)),
                retry_no_hit=raw.get("retry_no_hit", {}),
                recombination_screen=screen_info,
                registry_decisions=sorted(
                    [accession(k), status, reason]
                    for origin, k, status, reason in ledger
                    if status in {"excluded", "deferred", "review", "processed"}
                    and (accession(k) not in policy.rules
                         or raw.get("genus_queue", {}).get(accession(k)) == origin
                         or raw.get("retry_no_hit", {}).get(accession(k)) == origin)
                )
                if repo.history.name == "accessions.tsv"
                else [],
                no_complete_orfs=sorted(
                    accession(k) for _, k, s, why in ledger if s == "processed"
                ),
                short_orf1={
                    acc: sha256(seq.encode("ascii")).hexdigest()
                    for acc, seq, genus, _ in passing
                    if acc in accepted and len(seq) < 1800
                    and raw["files"][genus].get("minimum_by_accession", {}).get(acc) == 1500
                },
                additions_sha256={
                    p.relative_to(output).as_posix(): digest(p)
                    for p in sorted((stage / "src").rglob("*.fasta"))
                },
            )
            save_json(output / "run.json", info)
            for name in ("candidates.tsv", "summary.tsv"):
                shutil.copyfile(reports / name, stage / name)
            print(f"Staged {len(accepted)} additions in {output}", flush=True)
        except BaseException as exc:
            info.update(status="failed", error=str(exc))
            save_json(output / "run.json", info)
            raise
    return info
