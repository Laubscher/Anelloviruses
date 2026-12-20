"""Re-evaluate archived, unintegrated ORF1s after a reference decision changes."""

import json

from .acquisition import require
from .candidate_state import json_bytes, load_candidate, sha
from .config import locked
from .core import atomic_bytes, inventory
from .policy import CurationPolicy
from .registry import encode, parse, reason_code, refresh_json
from .review_reasons import _parts, _REFERENCE, eligible_rechecks
from .review_recheck import _evaluate, _record
from .start_revision import guard_revisions


def _references(row):
    return {ref for reason in _parts(row["reasons"]) if _REFERENCE.fullmatch(reason)
            for ref in reason.split("=", 1)[1].split(",")}


def _accepted(repo):
    from .reference_decisions import accepted_references
    return accepted_references(repo)


def verified_recheck(review, row, key):
    """Verify the provenance of an automatic result, never authorize integration."""
    check = row.get("recheck", {})
    token = check.get("request_id")
    receipt = review.get("automatic_rechecks", {}).get(token, {})
    return bool(receipt and receipt.get("action") == "automatic_reference_recheck"
                and receipt.get("request_id") == token
                and sha(json_bytes({k: v for k, v in receipt.items() if k != "request_id"})) == token
                and receipt.get("references", {}).get(key)
                and sha(json_bytes(receipt)) in row["origins"]
                and check.get("sequence_sha256") == row["sequence_sha256"])


def _changes(review, accepted, skip):
    """Check both active reference holds and earlier automatic results awaiting approval."""
    pending = {}
    for key, row in review["records"].items():
        if row["status"] != "open" or "orf1" not in row["kinds"] or row["accession"] in skip:
            continue
        previous = {}
        if verified_recheck(review, row, key):
            previous = review["automatic_rechecks"][row["recheck"]["request_id"]]["references"][key]
        refs = _references(row) | previous.keys()
        current = {ref: sha(json_bytes(accepted[ref])) if ref in accepted else None
                   for ref in refs if ref in accepted or ref in previous}
        if current != previous:
            pending[key] = current
    return pending


def recheck_references(repo, genera, observations, output, threads, changes, edits, *, ignored):
    """Return revised review ledgers. The ordinary candidate build writes each snapshot."""
    updated = {}
    accepted = entries = existing = policy = None
    with locked(repo.src):
        for genus in genera:
            path = repo.root / "candidates" / genus / "review.json"
            if not path.is_file():
                continue
            raw = path.read_bytes()
            if b"reference_review=" not in raw and b'"automatic_rechecks"' not in raw:
                continue
            bundle = load_candidate(repo, genus)
            review = edits.get(genus) or json.loads(bundle["files"]["review.json"])
            if accepted is None:
                accepted = _accepted(repo)
            skip = {item["accession"] for item in observations.get(genus, ())}
            skip.update(ignored(genus, bundle))
            pending = _changes(review, accepted, skip)
            if not pending:
                continue
            if entries is None:
                entries = parse(repo.history.read_bytes())
                existing = inventory(repo.src)[1]
                policy = CurationPolicy.load(repo.curation)
            selected, references = {}, {}
            for key, acc in eligible_rechecks(genus, bundle).items():
                if key not in pending or acc in existing:
                    continue
                row, entry = review["records"][key], entries.get(acc)
                if (entry and not entry.in_database and not entry.in_history
                        and entry.status == row["registry_status_at_hold"]
                        and entry.reason == reason_code("+".join(row["reasons"]))):
                    selected[acc] = row
                    references[key] = pending[key]
            if not selected:
                continue
            work = output / "reference-rechecks" / genus
            work.mkdir(parents=True, exist_ok=True)
            results = _evaluate(repo, genus, bundle, selected, work, threads, policy)
            require(set(results) == set(selected), "Incomplete automatic reference recheck")
            receipt = dict(action="automatic_reference_recheck", expected_state_sha256=bundle["state_sha256"],
                           references=references)
            token = sha(json_bytes(receipt))
            receipt["request_id"] = token
            _record(review, entries, selected, receipt, results)
            review.setdefault("automatic_rechecks", {})[token] = receipt
            updated[genus] = review
            for acc, (reason, _) in sorted(results.items()):
                print(f"Reference recheck {genus} {acc} - {reason}", flush=True)
        if updated:
            require(not (repo.src / "accessions.json").is_symlink(), "Check the accession registry")
            changes.enter_context(guard_revisions(repo, updated, []))
            atomic_bytes(repo.history, encode(entries))
            refresh_json(repo.src)
    return updated
