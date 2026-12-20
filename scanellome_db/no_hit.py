"""Read-only additions to a candidate genus tree from its own review ledger."""

import json

from .codons import amino_options
from .candidate_state import review_key, sha
from .config import GROUPS
from .core import DNA, accession, records


def _document(bundle, name):
    data = bundle["files"].get(name + ".json")
    expected = bundle.get("state", {}).get(name + "_sha256")
    if data is None and expected is None:
        return {}
    if not isinstance(data, bytes) or (expected is not None and sha(data) != expected):
        raise ValueError("Invalid candidate file: " + name)
    doc = json.loads(data)
    if not isinstance(doc, dict):
        raise ValueError("Expected a candidate object: " + name)
    return doc


def _review_orf(files, acc, key, row):
    digest = row["sequence_sha256"]
    name = f"sequences/{digest}.fasta"
    raw = files.get(name)
    if row["sequence_file"] != name or not isinstance(raw, bytes) or sha(raw) != row["file_sha256"]:
        raise ValueError("Invalid review FASTA")
    (header, seq), = records(raw.decode("ascii"))
    if header != digest or sha(seq.encode("ascii")) != digest or review_key(acc, seq) != key:
        raise ValueError("Review identity mismatch")
    # Match the preview input contract on runners without the tree dependencies.
    if not seq or not set(seq) <= DNA or len(seq) % 3 or (len(seq) == 3 and amino_options(seq) == {"*"}):
        raise ValueError("Invalid review ORF1")
    return seq


def review_sequences(genus, bundle, existing) -> dict[str, str]:
    return review_sets(genus, bundle, existing)[0]


def review_sets(genus, bundle, existing):
    """Return disjoint display-only tips for no-hit and multiple-species reviews."""
    if genus not in GROUPS or not bundle or bundle.get("state", {}).get("genus", genus) != genus:
        return {}, {}
    try:
        review = _document(bundle, "review")
        if review.get("genus") != genus or review.get("schema") != "scanellome-candidate-review-v1":
            return {}, {}
        rows = review["records"]
        if not isinstance(rows, dict) or not rows:
            return {}, {}
        members = _document(bundle, "members")
        tree = _document(bundle, "tree_snapshot")
        blocked = {accession(a) for a in existing}
        blocked.update(review.get("withdrawn", {}))
        blocked.update(review.get("start_revisions", {}))
        blocked.update(tree.get("representatives", []))
        blocked.update(item["accession"] for item in tree.get("omitted_records", []))
    except (KeyError, TypeError, ValueError):
        return {}, {}

    selected, reasons = {}, {}
    for key, row in rows.items():
        if not isinstance(row, dict) or not isinstance(row.get("accession"), str):
            continue
        try:
            acc = accession(row["accession"])
        except ValueError:
            continue
        if acc in blocked or acc.startswith("NODE_") or row.get("status") == "superseded":
            continue
        reason = row.get("reasons")
        if (row["accession"] != acc or row.get("status") != "open" or reason not in (["no_hit"], ["multiple_species"])
                or row.get("registry_status_at_hold") == "excluded" or reasons.setdefault(acc, reason) != reason
                or row.get("kinds") not in (["download"], ["orf1"], ["download", "orf1"])):
            blocked.add(acc)
            continue
        if reason == ["multiple_species"] and "orf1" in row["kinds"]:
            screen = row.get("recombination")
            if (not isinstance(screen, dict) or screen.get("sequence_sha256") != row.get("sequence_sha256")
                    or screen.get("status") not in ("signal", "no_signal", "incomplete")
                    or not isinstance(screen.get("species"), list)
                    or not all(isinstance(x, str) and x for x in screen["species"])
                    or len(set(screen["species"])) < 2):
                blocked.add(acc)
                continue
        elif "recombination" in row:
            blocked.add(acc)
            continue
        if "orf1" not in row["kinds"]:
            continue
        member = members.get(acc, {})
        if (acc in selected or not isinstance(member, dict) or member.get("status", "review") != "review"
                or member.get("sequence_sha256", row.get("sequence_sha256")) != row.get("sequence_sha256")):
            blocked.add(acc)
            continue
        selected[acc] = (key, row)

    no_hits, multiple = {}, {}
    for acc in sorted(selected.keys() - blocked):
        try:
            result = multiple if reasons[acc] == ["multiple_species"] else no_hits
            result[acc] = _review_orf(bundle["files"], acc, *selected[acc])
        except (KeyError, TypeError, ValueError):
            continue
    return no_hits, multiple
