"""Propose genus-only placements. No candidate member, species or release is created."""

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from .candidate_state import json_bytes, load_candidate, review_table, sha
from .config import GENERA, UNCLASSIFIED, save_json
from .core import accession, atomic_bytes, records, write_fasta, write_tsv
from .mirror import tree_evidence
from .mirror_catalog import ictv_genus
from .review_reasons import _cases
from .screening import genus_guide
from .unclassified import PREFIX, SOURCES, add_sources, export, local_reader

REPORT = "genus_preclassification"
COLUMNS = ("accession_version", "method", "genus", "group", "study_genus", "nt_genus",
           "aa_genus", "nt_references", "aa_references", "queue", "batch", "sequence_sha256")


def _candidates(repo):
    from .align import coding_translation
    from .core import InvalidORF1

    read = local_reader(repo.root)
    rows, data = export(read)
    add_sources(rows, read(SOURCES))
    info = {r["accession"]: r for r in rows}
    seqs = {accession(h): s for h, s in records(data.decode())}
    for acc, seq in seqs.items():
        row = info[acc]
        study = row.get("study", {})
        row["partial"] = study.get("partial") == "1"
        try:
            _, _, stops = coding_translation(seq)
            row["partial"] |= bool(stops)
        except InvalidORF1:
            row["partial"] = True
    return info, seqs


def _eligible_destinations(repo, hints, selected):
    """Do not overwrite another review, manual decision, member or newer version."""
    destinations = {}
    for genus in sorted({v["genus"] for v in hints.values()} & set(GENERA.values()) & set(selected)):
        bundle = load_candidate(repo, genus)
        if not bundle or "all_sequences.fasta" not in bundle["files"]:
            continue
        files = bundle["files"]
        ledger = json.loads(files["review.json"])
        blocked = set(json.loads(files["members.json"])) | set(ledger.get("monitored", {}))
        blocked.update(row["accession"] for row in ledger["records"].values())
        blocked.update(row["accession"] for row in json.loads(files["tree_snapshot.json"]).get("omitted_records", ()))
        previous = json.loads(files["tree_snapshot.json"]).get("curation_overlay", [])
        blocked.update(accession(h) for h, _ in records(files["all_sequences.fasta"].decode())
                       if accession(h) not in previous)
        for acc, hint in hints.items():
            if hint["genus"] == genus and acc not in blocked:
                destinations[acc] = genus
    return destinations


def anchor_identities(refs, seq, prediction, comparator):
    from .align import METHOD

    anchors = {a for m in ("nt", "aa") for a in (prediction.get(m) or {}).get("anchors", ())}
    result = []
    for key in sorted(anchors):
        genus, _, ref = refs[key]
        try:
            value, matches, length = comparator.compare(ref, seq)
        except ValueError:
            continue
        result.append(dict(reference=key, genus=genus, identity=round(float(value), 2),
                           matches=matches, denominator=length, identity_method=METHOD["revision"]))
    return sorted(result, key=lambda r: -r["identity"])


def analyse(repo, folder, threads, selected, *, snapshot=None):
    """Revisit open holds, including old ones absent from the latest download."""
    folder = Path(folder)
    if folder.exists() and any(folder.iterdir()):
        raise ValueError("Choose an empty location for the genus guides")
    info, seqs = _candidates(repo)
    if not info:
        return {}, {}, {}
    queries = {a: s for a, s in seqs.items() if not info[a]["partial"]}
    refs = genus_guide.panel(repo, seqs)
    predictions = genus_guide.infer(refs, queries, folder, threads)
    known = {}
    if snapshot and (snapshot / "family_survey.tsv").is_file():
        with (snapshot / "family_survey.tsv").open(newline="") as stream:
            known = {r["accession"]: r["reported_genus"] for r in csv.DictReader(stream, delimiter="\t")}
    tree, _ = tree_evidence(repo.root, {r["version"] for r in info.values() if "." in r["version"]})
    from .align import Comparator
    comparator = Comparator() if any(p.get("nt") or p.get("aa") for p in predictions.values()) else None
    hints, by_genus = {}, defaultdict(list)
    for acc, row in info.items():
        version = row["version"]
        result = predictions.get(acc, {})
        study = row.get("study", {}).get("reported_genus", "")
        other = (ictv_genus(acc), known.get(version), tree.get(version, ("", ""))[0])
        hint = genus_guide.decide(result.get("nt"), result.get("aa"), study=study,
                                  partial=row["partial"], other=other, unavailable="error" in result)
        hint.update(result, sequence_sha256=sha(seqs[acc].encode()), version=version)
        if comparator:
            hint["identities"] = anchor_identities(refs, seqs[acc], result, comparator)
        hints[acc] = hint
        if hint["genus"]:
            by_genus[hint["genus"]].append((
                f'{version},PROPOSED_GENUS={hint["genus"]},PROPOSED_GROUP={hint["group"] or "n/a"},'
                'SPECIES=Unclassified,STATUS=review', seqs[acc]))
    routes = _eligible_destinations(repo, hints, selected)
    routes = {a: g for a, g in routes.items() if not info[a].get("host_review")}
    rows = []
    for acc, row in sorted(info.items()):
        hint = hints[acc]
        result = predictions.get(acc, {})
        nt, aa = result.get("nt") or {}, result.get("aa") or {}
        rows.append([row["version"], hint["method"], hint["genus"], hint["group"],
                     row.get("study", {}).get("reported_genus", ""), nt.get("genus", ""), aa.get("genus", ""),
                     ",".join(nt.get("anchors", ())), ",".join(aa.get("anchors", ())),
                     routes.get(acc, UNCLASSIFIED), result.get("batch", ""), sha(seqs[acc].encode())])
    for genus, items in by_genus.items():
        (folder / "proposals").mkdir(exist_ok=True)
        write_fasta(folder / "proposals" / (genus + ".fasta"), items)
    save_json(folder / "evidence.json", predictions)
    write_tsv(folder / "placements.tsv", COLUMNS, rows)
    counts = Counter((r[1], r[2], r[9]) for r in rows)
    write_tsv(folder / "summary.tsv", ["method", "suggested_genus", "review_queue", "accessions"],
              [(*k, n) for k, n in sorted(counts.items())])
    return hints, routes, info


def prepare(repo, output, snapshot, threads, selected, changes):
    """Refresh evidence without closing or duplicating the original case."""
    from .start_revision import guard_revisions
    folder = repo.root / PREFIX
    if not (folder / "review.json").is_file():
        return {}
    hints, routes, _ = analyse(repo, output / REPORT, threads, GENERA.values(), snapshot=snapshot)
    targets = set(routes.values())
    for genus in GENERA.values():
        path = repo.root / "candidates" / genus / "tree_snapshot.json"
        if path.is_file() and json.loads(path.read_bytes()).get("curation_overlay"):
            targets.add(genus)
    changes.enter_context(guard_revisions(repo, sorted(targets), [folder / "review.json", folder / "review.tsv"]))
    raw = (folder / "review.json").read_bytes()
    review = json.loads(raw)
    for acc, _, row, _ in _cases(review, species_reviews=True):
        if acc in hints:
            row["genus_hint"] = dict(hints[acc], candidate=routes.get(acc, ""))
    if json.loads(raw) != review:
        atomic_bytes(folder / "review.json", json_bytes(review))
        atomic_bytes(folder / "review.tsv", review_table(review))
    from .genus_overlay import apply_overlay
    for genus in sorted(targets - set(selected)):
        bundle = load_candidate(repo, genus)
        files = bundle["files"]
        tree = {name: files[name] for name in ("all_sequences.fasta", "tree_snapshot.json")}
        projected, _ = apply_overlay(repo, genus, tree, bundle["state"]["counts"]["tree_sequences"])
        if projected != tree:
            selected.append(genus)
    return routes


def main():
    import argparse
    from .repository import Repository

    parser = argparse.ArgumentParser(description="Preview genus proposals without changing a candidate")
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    repo = Repository(args.repo)
    hints, routes, _ = analyse(repo, repo.output(args.out), args.threads, GENERA.values())
    print(f"{len(hints)} reviewed, {len(routes)} eligible for candidate trees. Preview only.")


if __name__ == "__main__":
    main()
