"""Refresh direct NT blocks and check membership without changing candidate snapshots."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .candidate_state import load_candidate, repository
from .config import GENERA, select_genera
from .core import accession, records, write_tsv
from .nt_direct import measure, counts
from .nt_store import GroupStore, PAIR, offset, scopes, write_block, write_index


def _align_batch(batch):
    return [(pos, *measure(left, right)) for pos, left, right in batch]


def _write_batches(pool, buf, batches):
    results = pool.map(_align_batch, batches) if pool else map(_align_batch, batches)
    for batch in results:
        for pos, m, n in batch:
            PAIR.pack_into(buf, pos, m, n)


def build(rows, store, group, pool=None, rebuild=False):
    """Copy verified counts for unchanged pairs. Bound the in-flight work."""
    size = len(rows)
    total = size*(size-1)//2
    keys = list(rows)
    digests = {key: sha256(seq.encode('ascii')).hexdigest() for key, seq in rows.items()}
    if not rebuild and group in store.blocks and size == store.blocks[group]["size"] and all(
            store.rows.get(a) == (group, i, digests[a], len(rows[a])) for i, a in enumerate(keys)):
        return store.data(group), 0
    buf = bytearray(total*PAIR.size)
    pending = [[]]
    fresh = 0
    for i, a in enumerate(keys):
        for j in range(i+1, size):
            b = keys[j]
            pos = offset(size, i, j)
            found = None if rebuild else store.lookup(a, b, digests[a], digests[b])
            if found is not None:
                PAIR.pack_into(buf, pos, *found)
                continue
            fresh += 1
            pending[-1].append((pos, rows[a], rows[b]))
            if len(pending[-1]) == 128:
                if len(pending) == 32:
                    _write_batches(pool, buf, pending)
                    pending = []
                pending.append([])
    _write_batches(pool, buf, pending)
    return buf, fresh


def alerts(rows, representatives, buf):
    """Report strict >95% using exact counts, including interspecies neighbours."""
    keys = [(a, i) for i, a in enumerate(rows) if a in representatives]
    for (a, i), (b, j) in combinations(keys, 2):
        m, n = PAIR.unpack_from(buf, offset(len(rows), i, j))
        if 100*m > 95*n:
            yield a, b, m, n, f"{100*m/n:.6f}"


def check_links(root, genus, files, out):
    """Independently rerank the snapshot in memory. Only emit the audit TSV."""
    from .candidate_links import rank_members
    from .curation_clusters import rank_projected

    members = json.loads(files["members.json"])
    projections = json.loads(files["tree_snapshot.json"]).get("curation_links", {})
    def eligible(name):
        return {accession(h): (h, seq) for h, seq in records(files[name].decode("ascii"))
                if accession(h) not in projections}
    current, reps = eligible("all_sequences.fasta"), eligible("representatives.fasta")
    current.update(reps)
    pending = {row.get("pending_representative") for row in members.values()} - {None}
    if pending - current.keys():
        raise ValueError("Resolve pending representatives before a full link audit")
    class VerifiedPairs:
        reused = 0
        store = GroupStore(root, genus)

        def compare(self, matrix, a, b, hashes, left, right):
            hit = self.store.lookup(a, b, hashes[a], hashes[b])
            if hit is None:
                return matrix.compare(left, right)[0]
            self.reused += 1
            return 100 * Fraction(*hit)

    summary = rank_members(out, genus, current, reps, members, {}, out,
                           pending_representatives=pending, archive=VerifiedPairs())
    if projections:
        tips = {accession(h): (h, seq) for h, seq in records(files["all_sequences.fasta"].decode("ascii"))}
        projected = rank_projected(tips, reps.keys(), projections, projections)
        summary["member_link_changes"] += sum(projected[k] != v for k, v in projections.items())
        write_tsv(out / "projections.tsv", ["accession", "current", "closest"],
                  ((k, v, projected[k]) for k, v in sorted(projections.items()) if k != v))
    with (out / "member_links.tsv").open() as handle:
        measured = sum(bool(row["final_identity_pct"]) for row in csv.DictReader(handle, delimiter="\t"))
    return dict(measured=measured, changes=summary["member_link_changes"],
                incomplete=summary["member_link_review"])


def run(root, genera, out, mode="refresh", workers=1, audit=False):
    from contextlib import nullcontext

    repo = repository(root)
    out = Path(out).absolute()
    if mode not in {"check", "refresh", "rebuild"} or not 1 <= workers <= 16:
        raise ValueError("Invalid NT matrix request")
    if out.exists() or out.resolve() != out or (
            out.is_relative_to(repo.root) and not out.is_relative_to(repo.root / "work")):
        raise ValueError("Choose a new directory under work/ or outside the repository")
    out.parent.mkdir(parents=True, exist_ok=True)
    report, warnings = [], []
    mismatches = 0
    with TemporaryDirectory(dir=out.parent) as work, (
            ProcessPoolExecutor(max_workers=workers) if workers > 1 else nullcontext()) as pool:
        work = Path(work)
        for genus in genera:
            bundle = load_candidate(repo, genus)
            if not bundle:
                raise ValueError("Missing candidate " + genus)
            files = bundle["files"]
            groups = scopes(genus, files)
            store = GroupStore(repo.root, genus)
            reps = {accession(h) for h, _ in records(files["representatives.fasta"].decode("ascii"))}
            target = work / "identities_nt" / genus
            index = {}
            if mode != "check":
                target.mkdir(parents=True)
            elif groups.keys() != store.blocks.keys():
                raise ValueError("Different group list for " + genus)
            for group in sorted(groups):
                rows = dict(sorted(groups[group].items()))
                n = len(rows)
                total = n*(n-1)//2
                meta = store.blocks.get(group, {})
                if mode == "check":
                    if meta.get("size") != n or not all(
                            store.rows.get(a) == (group, i, sha256(s.encode("ascii")).hexdigest(), len(s))
                            for i, (a, s) in enumerate(rows.items())):
                        raise ValueError(f"Stale NT block {genus} {group}")
                    buf, computed = store.data(group), 0
                else:
                    buf, computed = build(rows, store, group, pool, mode == "rebuild")
                    index[group] = write_block(target, group, rows, buf)
                    if mode == "rebuild" and meta and meta["records_sha256"] == index[group]["records_sha256"]:
                        mismatches += int(meta["data_sha256"] != index[group]["data_sha256"])
                found = list(alerts(rows, reps, buf))
                warnings.extend((genus, group, *hit) for hit in found)
                report.append((genus, group, n, total, total-computed, computed, len(found)))
                print(genus, group, total, "pairs,", computed, "calculated,", len(found), "alerts", flush=True)
            if mode != "check":
                write_index(target, genus, index)
                reader = GroupStore(work, genus)
                for group in index:
                    reader.data(group)
            if audit:
                folder = work / "audit" / genus
                folder.mkdir(parents=True)
                results = check_links(repo.root if mode == "check" else work, genus, files, folder)
                print(genus, results, flush=True)
                mismatches += results["changes"] + results["incomplete"]
            if sha256((repo.root / "candidates" / genus / "state.json").read_bytes()).hexdigest() != bundle["state_sha256"]:
                raise ValueError("Candidate changed during calculation")
        write_tsv(work / "alerts_gt95.tsv", ["genus", "group", "left", "right", "matches", "columns", "identity_pct"], warnings)
        write_tsv(work / "matrices.tsv", ["genus", "group", "records", "pairs", "reused", "calculated", "alerts_gt95"], report)
        work.rename(out)
    return mismatches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--genus", choices=["all", *GENERA], default="all")
    parser.add_argument("--mode", choices=["check", "refresh", "rebuild"], default="refresh")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--audit-links", action="store_true")
    args = parser.parse_args()
    if args.mode != "check" and counts is None:
        print("Using Biopython without the optional accelerator.", flush=True)
    genera = select_genera([args.genus], include_unclassified=False)
    if run(args.repo, genera, args.output, args.mode, args.workers, args.audit_links):
        raise SystemExit("Different identities or closer representatives found. See the audit files.")


if __name__ == "__main__":
    main()
