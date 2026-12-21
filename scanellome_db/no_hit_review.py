"""Resolve a single unassigned ORF1 from a pinned candidate tree."""

from contextlib import contextmanager
import csv
import os
import re

from .acquisition import require
from .candidate_state import review_key
from .config import GROUPS, genus_directories
from .core import accession, atomic_bytes, inventory, read_ictv, records, validate_orf1
from .metadata import accession_filename, fields, group_name, species_name
from .no_hit import review_sequences
from .policy import CurationPolicy
from .registry import Entry, release_entry
from .species_numbering import named_species, provisional_label, verify_number


def split_target(genus, target):
    parts = target.split("/") if isinstance(target, str) else []
    require(genus in GROUPS and len(parts) == 3, "Select a group, new candidate species and host")
    group, species, host = parts
    require(re.fullmatch(r"[A-Z]|NA", group) and
            (re.fullmatch(re.escape(genus) + r"-[a-z][a-z0-9]{0,62}", species)
             or provisional_label(genus, group, species)) and
            re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]{0,127}", host),
            "Invalid candidate species, group or host")
    group_name(genus, "db_" + genus + "-" + group)
    return group, species, host


def _reserved_names(repo, genus, bundle):
    names = set(read_ictv(repo.src))
    names.update(path.name for root in genus_directories(repo.src, genus) for path in root.iterdir())
    names.update(named_species(bundle["files"]["all_sequences.fasta"]))
    for path in repo.fasta.glob(genus + "_*.fasta"):
        names.update(named_species(path.read_bytes()))
    return names


def _new_files(repo, genus, bundle, target, acc, sequence, *, previous=None):
    group, species, host = split_target(genus, target)
    require(re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", acc), "Invalid individual accession")
    validate_orf1(sequence, acc)
    require(not CurationPolicy.load(repo.curation).quality(sequence), "The held ORF1 fails quality checks")
    root = repo.src / f"db_{genus}-{group}"
    require(root in genus_directories(repo.src, genus), "Choose an existing database group")
    lookup = repo.src / "lookUpTable"
    hosts, ictv = lookup / "HOST.csv", lookup / "ICTV.csv"
    require(not any(p.is_symlink() for p in (repo.src, lookup, hosts, ictv)), "Symlinked metadata path")
    with hosts.open(encoding="utf-8-sig", newline="") as stream:
        mappings = list(csv.reader(stream))
    codes = {code for code, name in mappings if name == host and re.fullmatch(r"[A-Za-z0-9_-]+", code)}
    require(codes and all(name == host for code, name in mappings if code in codes),
            "Choose a host with a verified code")
    filename = accession_filename(repo, acc, host)
    require(filename, "Unknown host")
    path = root / species / filename
    require(not os.path.lexists(path.parent), "Species already exists or is reserved")
    verify_number(genus, group, species, _reserved_names(repo, genus, bundle))
    if previous is None:
        previous = ictv.read_bytes()
    newline = b"" if not previous or previous.endswith(b"\n") else b"\n"
    return ictv, previous + newline + f"{species},FALSE\n".encode("ascii"), path


@contextmanager
def guard_additions(repo, genus, paths, new_folders=()):
    from .start_revision import guard_revisions

    created = []
    try:
        with guard_revisions(repo, [genus], paths):
            for folder in new_folders:
                folder.mkdir()
                created.append(folder)
            yield
    except BaseException:
        for folder in reversed(created):
            folder.rmdir()
        raise


def resolve(repo, genus, request, bundle, review, entries, changes):
    action, key = request["action"], request["review_id"]
    target = request.get("species", "")
    require(request.get("expected_state_sha256") == bundle["state_sha256"] and request.get("actor"),
            "Submit an unassigned ORF1 decision from a current candidate tree")
    require(action == "release" or (action == "exclude" and target == ""),
            "Choose exclusion or a new candidate species")
    row = review["records"][key]
    acc = row["accession"]
    existing = (h for h, _ in records(bundle["files"]["all_sequences.fasta"].decode()))
    seq = review_sequences(genus, bundle, existing).get(acc)
    require(seq and review_key(acc, seq) == key, "Choose the unique open no_hit ORF1")
    entry = entries.get(acc)
    require(entry and entry.status == "review" and entry.reason == "no_hit" and not entry.in_database
            and acc not in inventory(repo.src)[1], "Accession is no longer held as no_hit")
    require(not (repo.src / "accessions.json").is_symlink(), "Symlinked accession registry")
    release = action == "release"
    files = _new_files(repo, genus, bundle, target, acc, seq) if release else None
    paths = [files[0], files[2]] if files else []
    folders = [files[2].parent] if files else []
    changes.enter_context(guard_additions(repo, genus, paths, folders))
    if release:
        ictv, updated, path = files
        with path.open("xb") as stream:
            stream.write(f">{acc}\n{seq}\n".encode("ascii"))
        atomic_bytes(ictv, updated)
        entries[acc] = release_entry(path.parent.name)
    else:
        entries[acc] = Entry("excluded", "manual_exclusion", False, entry.in_history, "candidate_review")
    for item in review["records"].values():
        if item["accession"] == acc and item["status"] == "open":
            item.update(status="validated" if release else "rejected", resolution=request)


def verify_assignment(genus, bundle, request, row):
    group, species, host = split_target(genus, request["species"])
    expected_group = group_name(genus, "db_" + genus + "-" + group)
    for name in ("all_sequences.fasta", "representatives.fasta"):
        matches = [(h, seq) for h, seq in records(bundle["files"][name].decode())
                   if accession(h) == row["accession"]]
        require(len(matches) == 1, "Missing or ambiguous representative of the new species")
        (header, seq), = matches
        labels = fields(header)
        require(review_key(row["accession"], seq) == request["review_id"]
                and labels["GENUS"] == genus and labels["GROUP"] == expected_group
                and labels["SPECIES"] == species_name(genus, species)
                and labels["HOST"] == host and labels["ICTV"] == "False",
                "New candidate species differs from the review decision")
