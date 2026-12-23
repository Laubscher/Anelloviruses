"""One-time, coverage-checked consolidation of three candidate Beta 2026.2 pairs."""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .candidate_state import (
    candidate_lease, install_candidate, json_bytes, load_candidate, repository, sha, snapshot_files,
)
from .core import accession, atomic_bytes, records, write_tsv
from .metadata import annotated_records, fields, previous
from .representative_review import fasta_bytes

GENUS = "Betatorquevirus"
VERSION = "2026.2"
# Retired leader -> (retained leader, group, species suffix, affected original clusters).
PLAN = {
    "MN768741": ("MN770630", "D", "homini415", {
        "MN768741": ("MN768741",),
        "MN770630": ("MN770630", "BK069466", "MN771200", "MN773652", "MN773800", "MN774417"),
    }),
    "MN770940": ("MN768660", "F", "homini38", {
        "MN770940": ("MN770940", "MN768797"),
        "MN768660": ("MN768660", "MN774093", "MN774276"),
    }),
    "MN773978": ("MN770578", "A", "homini1", {
        "MN773978": ("MN773978",),
        "MN770578": ("MN770578", "MN770812", "MN770840", "MN770969", "MN771593", "MN773331",
                     "MN773680", "MN774142", "PV013319", "PV860118", "PV860119"),
    }),
}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _record(record):
    return sha("\n".join(record).encode("ascii"))


def approved_merge(key, published, protected, members, review):
    """A recorded merge exempts only the specific, unchanged published record."""
    if review.get("genus") != GENUS or key not in PLAN or key in protected:
        return False
    receipt = review.get("representative_merges", {}).get(key, {})
    keep = PLAN[key][0]
    row = members.get(key, {})
    return bool(receipt.get("version") == VERSION and receipt.get("retained") == keep
                and receipt.get("published_sha256") == _record(published)
                and keep in protected and receipt.get("retained_sequence_sha256") == sha(protected[keep][1].encode())
                and row.get("status") == "eligible" and row.get("representative") == keep
                and row.get("sequence_sha256") == sha(published[1].encode()))


def _prepare(repo, bundle):
    from .ictv_representatives import preferences
    from .representatives import make_aligner, identity

    state, files = bundle["state"], bundle["files"]
    published_path = previous(repo, GENUS)
    _check(state["target_version"] == VERSION and published_path.name == GENUS + "_2026.1.fasta",
           "Expected candidate Beta 2026.2 based on 2026.1")
    tree = json.loads(files["tree_snapshot.json"])
    _check(sha(published_path.read_bytes()) == tree["published_fasta_sha256"], "Published baseline changed")
    published = annotated_records(published_path)
    leaders = {accession(h): (h, s) for h, s in records(files["representatives.fasta"].decode("ascii"))}
    review = json.loads(files["review.json"])
    members = json.loads(files["members.json"])
    receipts = review.setdefault("representative_merges", {})
    if PLAN.keys() & receipts.keys():
        _check(all(approved_merge(k, published[k], leaders, members, review) for k in PLAN),
               "Incomplete or stale Beta merge decisions")
        return files
    ledger = json.loads(files.get("annotations.json", b"{}"))
    _check(not PLAN.keys() & preferences(repo.root, GENUS).keys(), "Cannot demote an ICTV exemplar")
    _check(not any(PLAN.keys() & ledger.get(bucket, {}).keys() for bucket in ("rules", "hosts", "ictv_corrections")),
           "Review representative annotations before merging")
    scope = {key for _, _, _, clusters in PLAN.values() for ids in clusters.values() for key in ids}
    panel = {accession(h): (h, s) for h, s in records(files["all_sequences.fasta"].decode("ascii"))
             if accession(h) in scope}
    _check(scope == panel.keys(), "Missing Beta cluster member")
    _check(not any(r["accession"] in scope and r["status"] == "open" for r in review["records"].values()),
           "Open review on an affected record")
    aligner = make_aligner()
    for old, (keep, group, suffix, clusters) in PLAN.items():
        for parent, keys in clusters.items():
            _check(parent in leaders and published.get(parent) == leaders[parent] == panel[parent],
                   "Expected unchanged published leader " + parent)
            actual = {k for k, v in members.items() if v.get("representative") == parent}
            _check(actual == set(keys), "Cluster membership changed for " + parent)
        evidence = {}
        for key in sorted(set(clusters[old]) | set(clusters[keep])):
            row, record = members[key], panel[key]
            tags = fields(record[0])
            _check(row["status"] == "eligible" and not row.get("link_review")
                   and not row.get("pending_representative")
                   and row["sequence_sha256"] == sha(record[1].encode()) and row["record_sha256"] == _record(record)
                   and (tags["GENUS"], tags["GROUP"], tags["SPECIES"]) == (GENUS, group, GENUS + "_" + suffix),
                   "Stale or incompatible Beta member " + key)
            aligned = aligner.align(panel[keep][1], record[1])[0]
            cols = int(aligned.length)
            same = round(identity(aligned) * cols)
            _check(100 * same >= 91 * cols and (key != old or 100 * same > 95 * cols),
                   "Insufficient direct ORF1 coverage for " + key)
            evidence[key] = {"matches": same, "columns": cols}
        receipts[old] = dict(version=VERSION, retained=keep, reassigned=list(clusters[old]),
                             published_sha256=_record(published[old]),
                             retained_sequence_sha256=members[keep]["sequence_sha256"],
                             direct_nt_coverage=evidence)
        for key in clusters[old]:
            members[key]["representative"] = keep
        del leaders[old]
    tree["representatives"] = sorted(leaders)
    new, _ = snapshot_files(
        repo, GENUS, fasta_bytes(leaders), members, review,
        {k: v for k, v in files.items() if k.startswith("sequences/")},
        version=VERSION, counts=dict(state["counts"], representatives=len(leaders)), previous=bundle,
        tree_files={"tree_snapshot.json": json_bytes(tree), "all_sequences.fasta": files["all_sequences.fasta"]})
    changed = {name for name in new.keys() | files.keys() if new.get(name) != files.get(name)}
    _check(changed == {"state.json", "tree_snapshot.json", "members.json", "review.json", "representatives.fasta"},
           "Unexpected candidate changes")
    return new


def _archive(repo, before, after):
    """Reindex just the changed roles. The existing measurement pages stay byte-identical."""
    from .identity_store import RECORDS, catalogue, iter_rows, read_index

    index = read_index(repo.root, GENUS)
    _check(index["state_sha256"] == sha(before["state.json"]) and index["target_version"] == VERSION,
           "Identity archive and candidate differ")
    for _ in iter_rows(repo.root, GENUS, index):
        pass
    table = catalogue(GENUS, before)
    current = catalogue(GENUS, after)
    for key in PLAN:
        values = table[key]
        _check(values[4] == "representative", "Unexpected previous role for " + key)
        table[key] = (*values[:4], "member", values[5])
    _check(current == table, "Unexpected change in identity catalogue")
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "records.tsv"
        write_tsv(path, RECORDS, ((k, *table[k]) for k in sorted(table)))
        raw = path.read_bytes()
    updated = dict(index, records_sha256=sha(raw), state_sha256=sha(after["state.json"]))
    return {"records.tsv": raw, "index.json": json_bytes(updated)}


def migrate(root, *, apply=False):
    repo = repository(root)
    with candidate_lease(repo) as acquired:
        _check(acquired, "A candidate cycle is running")
        bundle = load_candidate(repo, GENUS)
        _check(bundle is not None, "Missing Beta candidate")
        before = bundle["files"]
        after = _prepare(repo, bundle)
        if after is before:
            return "already applied"
        archive = _archive(repo, before, after)
        if not apply:
            return "verified"
        folder = repo.root / "identities" / GENUS
        backup = {k: (folder / k).read_bytes() for k in archive}
        installed = install_candidate(repo, GENUS, after, expected_state_hash=bundle["state_sha256"])
        try:
            for name, data in archive.items():
                atomic_bytes(folder / name, data)
        except BaseException:
            for name, data in backup.items():
                atomic_bytes(folder / name, data)
            install_candidate(repo, GENUS, before, expected_state_hash=installed["state_sha256"])
            raise
        return "applied"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path.cwd())
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    print("Beta", VERSION, migrate(args.root, apply=args.apply))
