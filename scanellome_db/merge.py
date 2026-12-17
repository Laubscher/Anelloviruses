"""Merge candidate species after explicit approval."""

import csv
import os
import re
import uuid
from .core import read_ictv, ictv_status, read_fasta, accession, digest, atomic_bytes
from .config import genus_directories, save_json, sync_directory, locked
from .application import publish_file


def _merge_species(repo, genus, from_species, into_species, output, apply):
    src = repo.src
    roots = genus_directories(src, genus)
    statuses = read_ictv(src)
    target = into_species
    sources = sorted(set(from_species))
    paths = {}
    for species in sources + [target]:
        found = [root / species for root in roots if (root / species).is_dir()]
        if len(found) != 1:
            raise ValueError("Missing or duplicate directory for species " + species)
        paths[species] = found[0]
    base = paths[target].parent
    if target in sources:
        raise ValueError("The destination is also a source")
    for species in sources + [target]:
        if (
            not re.fullmatch(re.escape(genus) + r"-[A-Za-z0-9_.-]+", species)
            or not paths[species].is_dir()
            or paths[species].is_symlink()
        ):
            raise ValueError(
                "Missing or unsupported directory for species " + species
            )
    if any(ictv_status(s, statuses) != "candidate" for s in sources):
        raise ValueError(
            "Each source must be marked False in lookUpTable/ICTV.csv. "
            "Official species, composite species and species with unknown status cannot be merged into another species."
        )
    if ictv_status(target, statuses) not in {"official", "candidate"}:
        raise ValueError("Unknown ICTV status for the target species")
    if base.is_symlink():
        raise ValueError("The genus directory cannot be a symbolic link")
    existing, filenames, additions, duplicates = {}, set(), [], []
    snapshots = {}
    for species in [target] + sources:
        files = sorted(paths[species].iterdir())
        if not files:
            raise ValueError("Empty directory for species " + species)
        snapshots[species] = {}
        for path in files:
            if path.is_symlink() or not path.is_file() or path.suffix != ".fasta":
                raise ValueError(
                    "Unexpected item in species directory: " + str(path)
                )
            rows = read_fasta(path)
            if len(rows) != 1:
                raise ValueError(
                    "Expected one sequence per file for the merge: " + str(path)
                )
            acc, seq = accession(rows[0][0]), rows[0][1]
            snapshots[species][path.name] = digest(path)
            if acc in existing:
                if species == target:
                    raise ValueError(
                        "Duplicate accession in target species: " + acc
                    )
                if existing[acc] != seq:
                    raise ValueError(
                        "Conflicting sequences for accession " + acc
                    )
                if species != target:
                    duplicates.append(str(path.relative_to(src)))
                continue
            if path.name in filenames:
                raise ValueError("Filename conflict: " + path.name)
            existing[acc] = seq
            filenames.add(path.name)
            if species != target:
                additions.append((path, paths[target] / path.name))
    lookup = src / "lookUpTable" / "ICTV.csv"
    lookup_before = lookup.read_bytes()
    lookup_after = "".join(
        line
        for line in lookup_before.decode().splitlines(keepends=True)
        if not (next(csv.reader([line]), []) or [""])[0].strip() in sources
    ).encode()
    plan = {
        "action": "merge",
        "genus": genus,
        "sources": sources,
        "target": target,
        "target_ictv": ictv_status(target, statuses),
        "src": str(src),
        "added_files": [str(dst.relative_to(src)) for old, dst in additions],
        "identical_accessions": duplicates,
        "applied": False,
    }
    print("Proposed merge: " + ", ".join(sources) + " -> " + target, flush=True)
    print(
        "%d files to add, %d existing accessions with identical sequences."
        % (len(additions), len(duplicates)),
        flush=True,
    )
    if not apply:
        print(
            "No changes made. Use --apply and --out to run this merge.",
            flush=True,
        )
        return plan
    if output is None:
        raise ValueError("Specify a new backup directory with --out")
    output = repo.output(output)
    output.mkdir(parents=True)
    backup = output / "backup"
    backup.mkdir()
    atomic_bytes(output / "ICTV.before.csv", lookup_before)
    plan["status"] = "applying"
    plan["source_directories"] = {
        species: str(paths[species].relative_to(src)) for species in sources
    }
    save_json(output / "merge.json", plan)
    print("Merge results and backups: " + str(output), flush=True)
    for species, expected in snapshots.items():
        files = list(paths[species].iterdir())
        if any(not p.is_file() or p.is_symlink() for p in files):
            raise RuntimeError("Directory contents changed for " + species)
        current = {p.name: digest(p) for p in files}
        if current != expected:
            raise RuntimeError("The database changed while preparing the merge for " + species)
    if lookup.read_bytes() != lookup_before:
        raise RuntimeError("ICTV.csv changed while preparing the merge")
    marker = src / ".scanellome-merge.json"
    save_json(marker, {"output": str(output)})
    transaction = uuid.uuid4().hex
    expected_files = {destination: digest(source) for source, destination in additions}
    try:
        for source, destination in additions:
            publish_file(source, destination, transaction)
            if digest(destination) != expected_files[destination]:
                raise RuntimeError("The source sequence changed during the merge")
        for species in sources:
            old = paths[species]
            saved = backup / old.parent.name / species
            saved.parent.mkdir(exist_ok=True)
            os.replace(old, saved)
            sync_directory(old.parent)
            sync_directory(saved.parent)
        atomic_bytes(lookup, lookup_after)
        plan["applied"] = True
        plan["status"] = "complete"
        save_json(output / "merge.json", plan)
    except BaseException as exc:
        errors = []
        try:
            current = lookup.read_bytes()
            if current == lookup_after:
                atomic_bytes(lookup, lookup_before)
            elif current != lookup_before:
                raise RuntimeError("ICTV.csv changed outside the merge")
        except Exception as error:
            errors.append(str(error))
        for species in reversed(sources):
            old = paths[species]
            saved = backup / old.parent.name / species
            try:
                if saved.exists():
                    if old.exists():
                        raise RuntimeError(
                            "Directory reappeared during the merge: " + str(old)
                        )
                    os.replace(saved, old)
                    sync_directory(old.parent)
            except Exception as error:
                errors.append(str(error))
        for path, expected in expected_files.items():
            try:
                if path.exists():
                    if digest(path) != expected:
                        raise RuntimeError(
                            "Copy changed during the merge: " + str(path)
                        )
                    path.unlink()
                    sync_directory(path.parent)
            except Exception as error:
                errors.append(str(error))
        plan.update(
            applied=False,
            status="rollback_failed" if errors else "rolled_back",
            error=str(exc),
            rollback_errors=errors,
        )
        save_json(output / "merge.json", plan)
        if errors:
            raise RuntimeError(
                "Merge interrupted. Rollback incomplete. See " + str(output)
            ) from exc
        marker.unlink(missing_ok=True)
        sync_directory(src)
        raise
    marker.unlink(missing_ok=True)
    sync_directory(src)
    print(
        "Merge complete. Original directories and lookup table saved in "
        + str(output),
        flush=True,
    )
    print(
        "Sequences under review remain pending. Resume classification from the download or extracted ORFs.",
        flush=True,
    )
    return plan


def merge_species(repo, genus, from_species, into_species, *, output=None, apply=False):
    """Allow only candidate species as merge sources."""
    if not from_species:
        raise ValueError("Select at least one source species")
    with locked(repo.src, shared=not apply):
        return _merge_species(repo, genus, from_species, into_species, output, apply)
