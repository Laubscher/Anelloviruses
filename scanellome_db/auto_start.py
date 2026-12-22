"""Boundaries of annotated candidate ORF1s. Source records are never edited here."""

from .core import (InvalidORF1, SPECIES_BOUNDARY, accession, read_fasta,
                   validate_orf1, write_fasta, write_tsv)
from .metadata import species_name


def first_atg(seq, acc, policy, *, minimum=1800):
    for offset in range(3, len(seq) - 2, 3):
        if seq[offset:offset + 3] == "ATG":
            revised = seq[offset:]
            try:
                validate_orf1(revised, acc, minimum=minimum)
            except InvalidORF1:
                break
            if policy.quality(revised):
                return None, "start_quality_failed"
            return offset, ""
    return None, "start_no_complete_atg"


def assigned(result):
    hits, species, decision, _, _ = result
    if (decision == "single_species" and species
            and {s for s, h in hits.items() if h[0] > SPECIES_BOUNDARY} == {species}):
        return species


def resolve_start(classifier, result, acc, seq, genus, policy, exceptions, log, *, minimum=1800):
    species = assigned(result)
    if not species:
        return result, seq, ""
    name = species_name(classifier.refs.species_genus[species], species)
    if (name, "ACG") in exceptions:
        log[acc] = (name, 1, len(seq), len(seq), "listed_exception")
        return result, seq, ""
    offset, why = first_atg(seq, acc, policy, minimum=minimum)
    if why:
        log[acc] = (name, "", len(seq), "", why)
        return result, seq, why
    revised = seq[offset:]
    classifier.forget(acc)
    checked = classifier.decide(acc, revised, genus)
    if assigned(checked) != species:
        why = "start_assignment_changed"
        log[acc] = (name, offset + 1, len(seq), len(revised), why)
        return result, seq, why
    log[acc] = (name, offset + 1, len(seq), len(revised), "ATG")
    return checked, revised, ""


def record_changes(reports, passing, log, changes, ledger):
    decisions = {accession(key): (status, reason) for _, key, status, reason in ledger}
    write_tsv(reports / "orf1_starts.tsv",
              ["accession", "species", "start_nt", "original_nt", "proposed_nt",
               "outcome", "status", "reason"],
              [(key, *row, *decisions[key]) for key, row in sorted(log.items())])
    if not changes:
        return
    for folder in (reports / "orf").glob("*/ORF1_candidates.fasta"):
        original = read_fasta(folder)
        if any(accession(h) in changes for h, _ in original):
            write_fasta(folder, [(h, changes.get(accession(h), s)) for h, s in original])
    passing[:] = [(a, changes.get(a, s), g, k) for a, s, g, k in passing]


def queue_existing(repo, selected, observations, edits, output, threads, changes):
    """Use the existing two-commit start correction workflow for stored records."""
    import json
    import uuid
    from .candidate_review import decide
    from .candidate_state import load_candidate, review_key, sha
    from .core import records
    from .metadata import fields
    from .policy import CurationPolicy
    from .registry import parse
    from .start_alerts import known_starts
    from .start_revision import guard_revisions

    known = known_starts(repo.root)
    entries = parse(repo.history.read_bytes())
    policy = CurationPolicy()
    actions = []
    for genus in selected:
        if genus in edits:
            continue
        bundle = load_candidate(repo, genus)
        if not bundle or "all_sequences.fasta" not in bundle["files"]:
            continue
        files = bundle["files"]
        ledger = json.loads(files["review.json"])
        members = json.loads(files["members.json"])
        revisions = []
        for h, seq in records(files["all_sequences.fasta"].decode()):
            if not seq.startswith("ACG") or (fields(h)["SPECIES"], "ACG") in known:
                continue
            acc = accession(h)
            status, member = entries.get(acc), members.get(acc, {})
            prior = ledger["records"].get(review_key(acc, seq), {})
            if (not status or status.status != "integrated" or status.reason != "record_present"
                    or not status.in_database or member.get("status") != "eligible"
                    or acc in ledger.get("monitored", {}) or acc in ledger.get("withdrawn", {})
                    or acc in ledger.get("start_revisions", {})
                    or (prior and not (prior.get("status") == "validated"
                                      and prior.get("reasons") == ["missing_ictv_status"]))):
                continue
            digest = sha(seq.encode())
            if member["sequence_sha256"] != digest:
                raise ValueError("ORF1 snapshot mismatch: " + acc)
            offset, reason = first_atg(seq, acc, policy)
            if reason:
                observations.setdefault(genus, []).append(dict(
                    accession=acc, sequence=seq, kind="orf1", header=h, reasons=[reason],
                    origin="auto_start:" + bundle["state_sha256"]))
            elif len(revisions) < 100:
                revisions.append(dict(accession=acc, start_nt=offset + 1, sequence_sha256=digest))
            else:
                continue
            actions.append((genus, acc, offset + 1 if offset else "", reason or "pending"))
        if revisions:
            changes.enter_context(guard_revisions(repo, [genus], []))
            request = dict(action="revise_start", genus=genus, actor="SCANellome-auto-start",
                           expected_state_sha256=bundle["state_sha256"], revisions=revisions,
                           request_id=str(uuid.uuid5(uuid.NAMESPACE_URL, "SCANellome/starts/" + bundle["state_sha256"])))
            edits[genus] = decide(repo, genus, request, output, threads, changes=changes)
    if actions:
        write_tsv(output / "existing_starts.tsv", ["genus", "accession", "start_nt", "decision"], actions)
        print(f"Existing ORF1 starts - {sum(row[3] == 'pending' for row in actions)} queued for the next update, "
              f"{sum(row[3] != 'pending' for row in actions)} for review", flush=True)
