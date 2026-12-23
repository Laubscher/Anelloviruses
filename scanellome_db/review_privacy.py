"""Keep ORF1s and audit metadata only, never the separate GenBank downloads."""

import argparse
import json
from pathlib import Path
import re

from .candidate_state import (
    candidate_lease, download_only, install_candidate, json_bytes, load_candidate, metadata_only,
    recover_candidates, repository, review_table, sha,
)
from .config import GENERA, UNCLASSIFIED
from .core import atomic_bytes, records


def minimize(review, files):
    """Remove only download-only bytes. Multiple accessions may share a digest."""
    from .review_removal import _verified

    kept, remove = set(), set()
    for key, row in review["records"].items():
        name = "sequences/" + row["sequence_sha256"] + ".fasta"
        if metadata_only(key, row):
            remove.add(name)
        elif not download_only(row):
            kept.add(name)
        elif name in files:
            if not _verified(files, key, row):
                raise ValueError("Unverified review download")
            (_, sequence), = records(files[name].decode("ascii"))
            row.update(metadata_only=True, sequence_file="", sequence_length=len(sequence))
            del row["file_sha256"]
            remove.add(name)
    removed = (remove - kept) & files.keys()
    for name in removed:
        del files[name]
    return removed


def refresh_published(pages, files, catalog, current_states):
    """Sanitise a Pages ledger even when its genus has no tree job.

    Only an exact metadata-only successor can inherit the site's editing
    permissions. An older tree keeps its actual generation and stays read-only.
    """
    rebound = {}
    for genus in GENERA.values():
        prefix = "candidates/" + genus.lower() + "/"
        folder = pages / prefix
        path = folder / "review.json"
        if path.resolve() != path.absolute():
            raise ValueError("Unsafe published review path")
        if not path.is_file():
            continue
        raw = path.read_bytes()
        review = json.loads(raw)
        if (review.get("schema") != "scanellome-candidate-review-v1" or review.get("genus") != genus
                or not any(download_only(row) and not row.get("metadata_only")
                           for row in review["records"].values())):
            continue

        def read(name):
            target = folder / name
            if target.resolve() != target.absolute() or not target.is_file():
                raise ValueError("Invalid published review file " + name)
            return target.read_bytes()

        state_raw = read("state.json")
        prior, state = sha(state_raw), json.loads(state_raw)
        if (state.get("genus") != genus or sha(raw) != state.get("review_sha256")
                or sha(read("review.tsv")) != state.get("review_tsv_sha256")):
            raise ValueError("Published review checksum mismatch for " + genus)
        sources = {}
        for key, row in review["records"].items():
            if not download_only(row) or metadata_only(key, row):
                continue
            name = row["sequence_file"]
            if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
                raise ValueError("Invalid published review path")
            if name not in sources:
                sources[name] = read(name)
        minimize(review, sources)
        ledger, table = json_bytes(review), review_table(review)
        state.update(review_sha256=sha(ledger), review_tsv_sha256=sha(table))
        current = current_states.get(genus)
        target = json.loads(current) if current else {}
        successor = dict(state, generation=state["generation"] + 1, parent_state_sha256=prior,
                         base_commit=target.get("base_commit"))
        projected = current if target == successor else json_bytes(state)
        files[prefix + "state.json"] = projected
        files[prefix + "review.json"] = ledger
        files[prefix + "review.tsv"] = table
        entry = catalog.get("genera", {}).get(genus)
        if not entry or entry.get("state_sha256") != prior:
            continue
        digest = sha(projected)
        generation = json.loads(projected)["generation"]
        entry.update(state_sha256=digest, generation=generation)
        if entry.get("frame_view_state") == prior:
            entry["frame_view_state"] = digest
        alignment = entry.get("representative_alignments", {})
        if alignment.get("state_sha256") == prior:
            alignment["state_sha256"] = digest
        for name in ("annotation_context.json", "group_review.json"):
            if (folder / name).is_file():
                data = json.loads(read(name))
                if data.get("state_sha256") == prior and data.get("genus") == genus:
                    data.update(state_sha256=digest, generation=generation)
                    files[prefix + name] = json_bytes(data)
        rebound[genus] = prior
    if rebound:
        files["candidates/catalog.json"] = json_bytes(catalog)
    return rebound


def published_parent(pages, genus, prior, current, service):
    """Recover a direct Git parent only for a byte-exact metadata-only Pages projection."""
    digest = prior["state_sha256"]
    if (service is None or current.get("parent_state_sha256") == digest
            or current["target_version"] != prior.get("target_version")
            or current["generation"] != prior["generation"] + 1):
        return digest
    commit = prior.get("producer_commit", "")
    if not re.fullmatch(r"[a-f0-9]{40}", commit) or genus not in GENERA.values():
        return digest
    prefix = "candidates/" + genus + "/"
    raw = service.blob(commit, prefix + "state.json")
    if not raw or sha(raw) != current.get("parent_state_sha256"):
        return digest
    state = json.loads(raw)
    if (state.get("genus") != genus or state.get("generation") != prior["generation"]
            or state.get("target_version") != prior["target_version"]):
        return digest
    source = service.blob(commit, prefix + "review.json")
    if not source or sha(source) != state.get("review_sha256"):
        return digest
    review = json.loads(source)
    if review.get("genus") != genus or sha(review_table(review)) != state.get("review_tsv_sha256"):
        return digest
    # The original writer used >digest, newline, sequence and newline. Read only Git
    # blob lengths so recovery cannot restore discarded GenBank downloads to Pages.
    sizes = {}
    for row in service.git("ls-tree", "-rlz", commit, "--", prefix + "sequences").split(b"\0"):
        if row:
            header, path = row.split(b"\t", 1)
            mode, kind, _, size = header.split()
            if mode == b"100644" and kind == b"blob":
                sizes[path.decode("ascii")] = int(size)
    changed = False
    for key, row in review["records"].items():
        if not download_only(row) or metadata_only(key, row):
            continue
        name = "sequences/" + row["sequence_sha256"] + ".fasta"
        if row.get("sequence_file") != name or prefix + name not in sizes:
            return digest
        length = sizes[prefix + name] - len(row["sequence_sha256"]) - 3
        row.update(metadata_only=True, sequence_length=length, sequence_file="")
        del row["file_sha256"]
        metadata_only(key, row)
        changed = True
    if not changed:
        return digest
    ledger, table = json_bytes(review), review_table(review)
    state.update(review_sha256=sha(ledger), review_tsv_sha256=sha(table))
    projected = json_bytes(state)
    if sha(projected) != digest:
        return digest
    for name, expected in (("state.json", projected), ("review.json", ledger), ("review.tsv", table)):
        path = Path(pages) / prefix.lower() / name
        if path.resolve() != path.absolute() or not path.is_file() or path.read_bytes() != expected:
            return digest
    return sha(raw)


def _replaced_review(checkout, files, prefix, genus, old_raw, new, service):
    """A ledger-only refresh cannot retire ORF1 files from a published snapshot."""
    from .candidate_pages import STATE_SCHEMA, _generation_change

    name = prefix + "state.json"
    prior = checkout / name
    if name not in files or not prior.is_file():
        return False
    if prior.resolve() != prior.absolute():
        raise ValueError("Unsafe published candidate state")
    raw = prior.read_bytes()
    before, after = json.loads(raw), json.loads(files[name])
    if (new.get("schema") != "scanellome-candidate-review-v1" or new.get("genus") != genus
            or not isinstance(new.get("records"), dict)
            or any(s.get("schema") != STATE_SCHEMA or s.get("genus") != genus for s in (before, after))
            or before.get("review_sha256") != sha(old_raw)
            or after.get("review_sha256") != sha(files[prefix + "review.json"])):
        raise ValueError("Unverified replacement of published review")
    parent = sha(raw)
    catalog = checkout / "candidates/catalog.json"
    if (after.get("parent_state_sha256") != parent and service is not None
            and catalog.resolve() == catalog.absolute() and catalog.is_file()):
        entry = json.loads(catalog.read_bytes()).get("genera", {}).get(genus, {})
        if entry.get("state_sha256") == parent:
            parent = published_parent(checkout, genus, entry, after, service)
    return _generation_change(before, after, parent) > 0


def obsolete_downloads(checkout, files, *, service=None):
    """Retire raw downloads and ORF1 files orphaned by a verified replacement."""
    obsolete = set()
    for genus in GENERA.values():
        prefix = "candidates/" + genus.lower() + "/"
        name = prefix + "review.json"
        if name not in files:
            continue
        replacement = json.loads(files[name])
        current = replacement.get("records", {})
        retained = {row.get("sequence_file") for row in current.values()}
        retired = {row["sequence_sha256"] for key, row in current.items() if metadata_only(key, row)}
        removed_orfs = {}
        previous = checkout / name
        if previous.resolve() != previous.absolute():
            raise ValueError("Unsafe prior review path")
        if previous.is_file():
            old_raw = previous.read_bytes()
            old = json.loads(old_raw)
            if old.get("schema") == "scanellome-candidate-review-v1" and old.get("genus") == genus:
                removed = old["records"].keys() - current.keys()
                if removed and not _replaced_review(checkout, files, prefix, genus, old_raw, replacement, service):
                    removed.clear()
                for key, row in old["records"].items():
                    digest = row.get("sequence_sha256", "")
                    if ((download_only(row) or key in removed) and re.fullmatch("[a-f0-9]{64}", digest)
                            and row.get("sequence_file") == "sequences/" + digest + ".fasta"):
                        retired.add(digest)
                        if not download_only(row):
                            removed_orfs[digest] = (key, row)
                    elif not download_only(row):
                        retained.add(row.get("sequence_file"))
        for digest in retired:
            relative = "sequences/" + digest + ".fasta"
            path = checkout / prefix / relative
            if relative in retained or prefix + relative in files or not path.exists():
                continue
            if path.is_symlink() or path.parent.is_symlink() or path.resolve() != path.absolute():
                raise ValueError("Unsafe published review download")
            raw = path.read_bytes()
            if digest in removed_orfs:
                from .review_removal import _verified
                if not _verified({relative: raw}, *removed_orfs[digest]):
                    raise ValueError("Published review ORF1 changed")
            (header, seq), = records(raw.decode("ascii"))
            if header != digest or sha(seq.encode()) != header:
                raise ValueError("Published review download changed")
            obsolete.add(prefix + relative)
    return obsolete


def _unclassified(folder):
    from .review_removal import _verified

    files = {}
    for name in ("review.json", "review.tsv"):
        path = folder / name
        if path.is_symlink() or not path.is_file():
            raise ValueError("Missing Unclassified ledger")
        files[name] = path.read_bytes()
    review = json.loads(files["review.json"])
    if (review.get("schema") != "scanellome-candidate-review-v1"
            or review.get("genus") != UNCLASSIFIED or files["review.tsv"] != review_table(review)):
        raise ValueError("Inconsistent Unclassified ledger")
    for key, row in review["records"].items():
        if metadata_only(key, row):
            continue
        name = row["sequence_file"]
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Unsafe Unclassified review path")
        path = folder / name
        if path.is_symlink() or path.parent.is_symlink() or not path.is_file():
            raise ValueError("Missing Unclassified review file")
        files[name] = path.read_bytes()
        if not _verified(files, key, row):
            raise ValueError("Unverified Unclassified review file")
    return files


def _plan(repo, genus):
    from .identity_store import read_index

    folder = repo.root / "candidates" / genus
    if folder.resolve() != folder:
        raise ValueError("Unsafe candidate directory")
    if not folder.exists():
        return None
    if genus == UNCLASSIFIED:
        before = _unclassified(folder)
    else:
        before = load_candidate(repo, genus)["files"]
        # A directory transaction must never drop unrelated files.
        for path in folder.rglob("*"):
            name = path.relative_to(folder).as_posix()
            if path.is_symlink() or name not in before and not (name == "sequences" and path.is_dir()):
                raise ValueError("Unexpected candidate path " + str(path))
    review = json.loads(before["review.json"])
    if not any(download_only(r) and not r.get("metadata_only")
               for r in review["records"].values()):
        return None
    after = before.copy()
    removed = minimize(review, after)
    after["review.json"] = json_bytes(review)
    after["review.tsv"] = review_table(review)
    index_change = None
    if genus != UNCLASSIFIED:
        state = json.loads(before["state.json"])
        prior = sha(before["state.json"])
        state.update(generation=state["generation"] + 1, parent_state_sha256=prior,
                     base_commit=repo.revision() or state.get("base_commit"),
                     review_sha256=sha(after["review.json"]), review_tsv_sha256=sha(after["review.tsv"]))
        after["state.json"] = json_bytes(state)
        path = repo.root / "identities" / genus / "index.json"
        if path.exists() or path.is_symlink():
            index = read_index(repo.root, genus)
            if index["state_sha256"] != prior or index["target_version"] != state["target_version"]:
                raise ValueError("Stale identity snapshot for " + genus)
            index["state_sha256"] = sha(after["state.json"])
            index_change = path, path.read_bytes(), json_bytes(index)
    return folder, before, after, removed, index_change


def migrate(root, *, apply=False):
    """Preflight all ledgers. Keep review IDs, statuses and identity measurements intact."""
    from contextlib import ExitStack

    repo = repository(root)
    with candidate_lease(repo) as acquired, ExitStack() as rollback:
        if not acquired:
            raise RuntimeError("A candidate update is running")
        if apply:
            recover_candidates(repo)
        plans = [p for genus in (*GENERA.values(), UNCLASSIFIED) if (p := _plan(repo, genus))]
        if apply:
            for folder, before, after, removed, index in plans:
                if folder.name == UNCLASSIFIED:
                    for name in ("review.json", "review.tsv", *sorted(removed)):
                        path = folder / name
                        if path.is_symlink() or path.read_bytes() != before[name]:
                            raise ValueError("Unclassified review changed")
                        if name in removed:
                            path.unlink()
                        else:
                            atomic_bytes(path, after[name])
                        rollback.callback(atomic_bytes, path, before[name])
                else:
                    install_candidate(repo, folder.name, after, expected_state_hash=sha(before["state.json"]))
                    rollback.callback(install_candidate, repo, folder.name, before,
                                      expected_state_hash=sha(after["state.json"]))
                    if index:
                        path, old, new = index
                        if path.is_symlink() or path.read_bytes() != old:
                            raise ValueError("Identity snapshot changed")
                        atomic_bytes(path, new)
                        rollback.callback(atomic_bytes, path, old)
            rollback.pop_all()
        return {folder.name: len(removed) for folder, _, _, removed, _ in plans}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    parser.add_argument("--apply", action="store_true", help="Migrate current ledgers in place")
    args = parser.parse_args()
    totals = migrate(args.repo, apply=args.apply)
    print("Removed" if args.apply else "Would remove", sum(totals.values()), "raw FASTAs")
    for genus, count in totals.items():
        print(f"  {genus} {count}")


if __name__ == "__main__":
    main()
