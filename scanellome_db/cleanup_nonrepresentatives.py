"""Retire curated non-representatives without deleting their accession history.

python -m scanellome_db.cleanup_nonrepresentatives --file exclusions.tsv
The default is a preview. Repeat with --apply to write the validated changes.
"""

import argparse
from collections.abc import Mapping
import csv
import json
from pathlib import Path
import re
import tempfile

from . import candidate_pages, candidate_state as cs, identity_store as ids, registry
from .config import GENERA, UNCLASSIFIED, locked
from .core import accession, atomic_bytes, fasta_accessions, records
from .genus_queue import PARTIAL
from .metadata import version
from .repository import Repository
from .review_privacy import _unclassified


DEFAULT_REASON = "probable_incomplete_orf"
REASONS = PARTIAL | {DEFAULT_REASON, "partial_orf1", "manual_withdrawal", "invalid_orf"}
TOKEN = re.compile(r"(?<![A-Za-z0-9])[A-Z][A-Z0-9_]*[0-9](?![A-Za-z0-9])")


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _guard(path):
    _check(path.resolve() == path, "Unsafe cleanup path " + str(path))
    return path


def _content(path):
    return _guard(path).read_bytes() if path.exists() else None


class _Plan:
    def __init__(self, repo, reasons, revision, evidence):
        self.repo = repo
        self.versions = {k: v.split("=")[1] for k, v in evidence.items()}
        self.keys = set(reasons)
        self.revision = revision
        self.writes = {}
        self.changed = set()
        self.stats = {}

    def put(self, path, before, after):
        _guard(path)
        if before != after:
            _check(path not in self.writes and self.repo.root in path.parents, "Invalid cleanup target")
            self.writes[path] = before, after

    def replace(self, folder, before, after):
        for name in sorted(before.keys() | after.keys()):
            self.put(folder / name, before.get(name), after.get(name))

    def apply(self):
        _check(self.revision == self.repo.revision(), "Repository changed during cleanup")
        for path, (before, _) in self.writes.items():
            _check(_content(path) == before, "Concurrent change in " + str(path))
        done = []
        try:
            for path, (before, after) in self.writes.items():
                done.append((path, before))
                if after is None:
                    path.unlink()
                else:
                    atomic_bytes(path, after)
        except BaseException:
            for path, data in reversed(done):
                if data is None:
                    path.unlink(missing_ok=True)
                else:
                    atomic_bytes(path, data)
            raise

    def check_version(self, key, observed):
        if key in self.versions and "." in observed:
            _check(self.versions[key] == observed, "Conflicting accession version for " + key)

    def sources(self, entries):
        found = set()
        for path in sorted(self.repo.src.glob("db_*/*/*.fasta")):
            keys = set(fasta_accessions(_guard(path)))
            if not keys & self.keys:
                continue
            _check(len(keys) == 1, "Multi-accession source " + str(path))
            self.changed.update(keys)
            if not path.parents[1].name.startswith("db_Group"):
                found.update(keys)
            self.put(path, path.read_bytes(), None)
        _check(found == {k for k in self.keys if entries[k].in_database},
               "Source inventory and registry disagree")
        config = self.repo.root / "config"
        for name in ("sample_metadata.tsv", "unclassified_sources.tsv"):
            path = config / name
            data = _content(path)
            if data is None:
                continue
            lines = data.splitlines(keepends=True)
            kept = lines[:1]
            for line in lines[1:]:
                fields = line.decode().rstrip("\r\n").split("\t")
                key = accession(fields[0])
                self.check_version(key, fields[1] if name == "sample_metadata.tsv" else fields[0])
                if key in self.keys:
                    self.changed.add(key)
                else:
                    kept.append(line)
            self.put(path, data, b"".join(kept))
        path = config / "unclassified_placements.json"
        data = _content(path)
        if data:
            obj = json.loads(data)
            drop = obj.keys() & self.keys
            if drop:
                self.changed.update(drop)
                for key in drop:
                    del obj[key]
                self.put(path, data, (json.dumps(obj, indent=2, ensure_ascii=False) + "\n").encode())

    def identities(self, genus, bundle, files):
        folder = _guard(self.repo.root / "identities" / genus)
        if not folder.exists():
            return 0
        index = ids.read_index(self.repo.root, genus)
        _check(index["state_sha256"] == bundle["state_sha256"]
               and index["method"] == ids.align.METHOD, "Stale identity archive for " + genus)
        before = {p.name: _guard(p).read_bytes() for p in folder.iterdir()}
        old = ids._read_records(before["records.tsv"], index)
        _check(not any(old[k][4] == "representative" for k in old.keys() & self.keys),
               "Refusing to retire a matrix representative")
        kept = {k: row for k, row in old.items() if k not in self.keys}
        _check(kept == ids.catalogue(genus, files), "Inconsistent identity catalogue for " + genus)
        if len(kept) == len(old):
            # Only the snapshot hash changed. Do not rewrite the pages.
            index["state_sha256"] = cs.sha(files["state.json"])
            self.put(folder / "index.json", before["index.json"],
                     (json.dumps(index, indent=2, sort_keys=True) + "\n").encode())
            return 0
        remaining = (row for row in ids._pairs(index, old, before.__getitem__)
                     if row[0] in kept and row[1] in kept)
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / genus
            updated = ids._write_index(target, genus, files["state.json"], kept, remaining)
            self.replace(folder, before, {p.name: p.read_bytes() for p in target.iterdir()})
        return index["pair_count"] - updated["pair_count"]

    def candidates(self, genus):
        folder = _guard(self.repo.root / "candidates" / genus)
        if not folder.exists():
            return
        # A preliminary scan avoids rewriting or incrementing unrelated genera.
        hit = set()
        for path in folder.glob("*.json"):
            hit.update(self.keys.intersection(TOKEN.findall(_guard(path).read_text())))
        for name in ("all_sequences.fasta", "representatives.fasta"):
            if (folder / name).exists():
                hit.update(self.keys.intersection(fasta_accessions(_guard(folder / name))))
        if not hit:
            return
        self.changed.update(hit)
        if genus == UNCLASSIFIED:
            before = _unclassified(folder)
            if (folder / "samples.json").exists():
                before["samples.json"] = _guard(folder / "samples.json").read_bytes()
        else:
            bundle = cs.load_candidate(self.repo, genus)
            candidate_pages.validate_state(genus, bundle)
            before = bundle["files"]
        after = dict(before)
        review = json.loads(before["review.json"])
        observed = dict(review.get("observed_versions", {}))
        removed = _clean_review(review, self.keys)
        used = {row.get("sequence_file") for row in review["records"].values()}
        for name in before:
            if name.startswith("sequences/") and name not in used:
                del after[name]
        after["review.json"] = cs.json_bytes(review)
        after["review.tsv"] = cs.review_table(review)
        if "samples.json" in before:
            samples = json.loads(before["samples.json"])
            for label in samples:
                key = accession(label)
                # A review-only search can observe a new version without replacing its old sample.
                if genus != UNCLASSIFIED or self.versions.get(key) not in observed.get(key, []):
                    self.check_version(key, label)
            after["samples.json"] = cs.json_bytes({k: row for k, row in samples.items()
                                                   if accession(k) not in self.keys})
        stats = dict(review_removed=len(removed), tree_removed=0, pairs_removed=0)
        if genus != UNCLASSIFIED:
            stats["tree_removed"] = _filter_tree(before, after, self.keys)
            state = dict(bundle["state"], generation=bundle["state"]["generation"] + 1,
                         base_commit=self.revision, parent_state_sha256=bundle["state_sha256"])
            counts = dict(state["counts"])
            counts["open_review"] = sum(r["status"] == "open" for r in review["records"].values())
            counts["eligible_sequences"] = sum(r["status"] == "eligible"
                                                 for r in json.loads(after["members.json"]).values())
            if "all_sequences.fasta" in after:
                counts["tree_sequences"] -= stats["tree_removed"]
            state["counts"] = counts
            for name, field in candidate_pages.state_files(state).items():
                state[field] = cs.sha(after[name])
            after["state.json"] = cs.json_bytes(state)
            candidate_pages.validate_state(genus, dict(files=after, state=state,
                                                         state_sha256=cs.sha(after["state.json"])))
            stats["pairs_removed"] = self.identities(genus, bundle, after)
            stats["generation"] = state["generation"]
        for name, raw in after.items():
            if name.endswith((".json", ".tsv")):
                left = self.keys.intersection(TOKEN.findall(raw.decode()))
                _check(not left, f"Unresolved reference in {genus}/{name}: {sorted(left)[:4]}")
        self.replace(folder, before, after)
        self.stats[genus] = stats


def _clean_review(review, keys):
    records_by_id = review["records"]
    removed = {i for i, row in records_by_id.items() if row["accession"] in keys}
    for i in removed:
        del records_by_id[i]
    for field in ("withdrawn", "monitored", "start_revisions", "automatic_rechecks", "observed_versions"):
        section = review.get(field, {})
        for key in section.keys() & (keys | removed):
            del section[key]
    if "decisions" in review:
        keep = []
        for item in review["decisions"]:
            if item.get("review_id") in removed or item.get("accession") in keys:
                continue
            for field, blocked in (("accessions", keys), ("ignore_accessions", keys), ("review_ids", removed)):
                if field in item:
                    item[field] = [k for k in item[field] if k not in blocked]
            for field in ("revisions", "decisions"):
                if field in item:
                    item[field] = [r for r in item[field] if r.get("accession") not in keys
                                   and r.get("review_id") not in removed]
            if all(item.get(field, True) for field in ("accessions", "review_ids", "decisions", "revisions")):
                keep.append(item)
        review["decisions"] = keep
    return removed


def _filter_tree(before, after, keys):
    members = json.loads(before["members.json"])
    members = {k: row for k, row in members.items() if k not in keys}
    _check(not any(r.get("representative") in keys for r in members.values()), "Dependent members remain")
    after["members.json"] = cs.json_bytes(members)
    if "annotations.json" in before:
        annotations = json.loads(before["annotations.json"])
        for field, section in annotations.items():
            if isinstance(section, dict) and field not in ("requests", "rules"):
                for key in section.keys() & keys:
                    del section[key]
        after["annotations.json"] = cs.json_bytes(annotations)
    if "tree_snapshot.json" not in before:
        return 0
    tree = json.loads(before["tree_snapshot.json"])
    _check(not keys.intersection(tree["representatives"] + tree["published_representatives"]),
           "Cannot remove a representative from a snapshot")
    rows = records(before["all_sequences.fasta"].decode())
    keep = [(h, s) for h, s in rows if accession(h) not in keys]
    if len(keep) != len(rows):
        after["all_sequences.fasta"] = "".join(f">{h}\n{s}\n" for h, s in keep).encode("ascii")
        tree.update(groups=cs.tree_groups(keep), sha256=cs.sha(after["all_sequences.fasta"]))
    if "curation_overlay" in tree:
        tree["curation_overlay"] = [k for k in tree["curation_overlay"] if k not in keys]
        if not tree["curation_overlay"]:
            del tree["curation_overlay"]
    if "omitted_records" in tree:
        tree["omitted_records"] = [r for r in tree["omitted_records"] if r["accession"] not in keys]
    after["tree_snapshot.json"] = cs.json_bytes(tree)
    return len(rows) - len(keep)


def _protected(repo):
    candidates = repo.root / "candidates"
    paths = list(candidates.glob("*/representatives.fasta")) + list(candidates.glob("*.fasta"))
    for genus in GENERA.values():
        published = list(repo.fasta.glob(genus + "_*.fasta"))
        if published:
            paths.append(max(published, key=lambda p: version(p.stem[len(genus) + 1:])))
    protected = {k for path in paths for k in fasta_accessions(_guard(path))}
    # Some reference accessions also have a failed extraction in the review queue.
    config = repo.root / "config"
    for path, field in ((config / "ictv_exemplars.tsv", "accession"),
                        (config / "external_orf1/manifest.tsv", "accession_version"),
                        (repo.root / "scanellome_db/ictv_anelloviridae.tsv", "accession")):
        if path.exists():
            with _guard(path).open(encoding="utf-8-sig", newline="") as stream:
                for row in csv.DictReader(stream, delimiter="\t"):
                    if row.get("status", "included") == "included":
                        protected.add(accession(row[field]))
    return protected


def cleanup(root, accessions, *, apply=False, reason=DEFAULT_REASON, evidence=None):
    """Validate the entire selection before any write. Never change public FASTA files."""
    repo = Repository(root)
    if isinstance(accessions, str):
        accessions = [accessions]
    reasons = dict(accessions) if isinstance(accessions, Mapping) else dict.fromkeys(accessions, reason)
    _check(reasons and all(re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", k) and v in REASONS
                           for k, v in reasons.items()), "Expected unversioned accessions and valid reasons")
    evidence = evidence or {}
    for key, item in evidence.items():
        _check(key in reasons and re.fullmatch(r"(ENA|NCBI)=" + re.escape(key) + r"[.]\d+", item),
               "Evidence version mismatch for " + key)
    with cs.candidate_lease(repo) as acquired, locked(repo.src):
        _check(acquired, "Another operation is changing candidates")
        revision = repo.revision()
        _check(revision and repo.history.name == "accessions.tsv", "Expected a Git checkout and accession registry")
        raw = _guard(repo.history).read_bytes()
        entries = registry.parse(raw)
        public = repo.src / "accessions.json"
        _check(_content(public) == registry.json_bytes(raw), "Registry exports disagree")
        unknown = reasons.keys() - entries.keys()
        _check(not unknown, "Unknown accessions: " + str(sorted(unknown)[:10]))
        protected = reasons.keys() & _protected(repo)
        _check(not protected, "Protected representatives: " + str(sorted(protected)[:10]))
        plan = _Plan(repo, reasons, revision, evidence)
        plan.sources(entries)
        for genus in (*GENERA.values(), UNCLASSIFIED):
            plan.candidates(genus)
        for key, why in sorted(reasons.items()):
            old = entries[key]
            previous = [] if old.reason in {"record_present", "start_revision_pending", "no_hit"} else old.reason.split("|")
            source = old.source.split("|")
            if key in evidence:
                source.append(evidence[key])
            row = registry.Entry("excluded", "|".join(dict.fromkeys([why, *previous])), False,
                                 old.in_history, "|".join(dict.fromkeys(source)))
            if row != old:
                entries[key] = row
                plan.changed.add(key)
        data = registry.encode(entries)
        plan.put(repo.history, raw, data)
        plan.put(public, registry.json_bytes(raw), registry.json_bytes(data))
        if apply:
            plan.apply()
        return dict(applied=apply, changed=len(plan.changed), files_changed=len(plan.writes),
                    pairs_removed=sum(row["pairs_removed"] for row in plan.stats.values()),
                    genera=list(plan.stats), details=plan.stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--reason", choices=sorted(REASONS), default=DEFAULT_REASON)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--file", type=Path, help="TSV with accession, optional reason and evidence columns")
    source.add_argument("--accessions", nargs="+")
    args = parser.parse_args()
    reasons, evidence = {}, {}
    if args.file:
        with args.file.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            _check("accession" in (reader.fieldnames or []), "Missing accession column")
            for row in reader:
                key = row["accession"]
                _check(key and key not in reasons, "Empty or duplicate accession")
                reasons[key] = row.get("reason") or args.reason
                if row.get("evidence"):
                    evidence[key] = row["evidence"]
    else:
        reasons = dict.fromkeys(args.accessions, args.reason)
    print(json.dumps(cleanup(args.repo, reasons, apply=args.apply, evidence=evidence), indent=2))


if __name__ == "__main__":
    main()
