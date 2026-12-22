"""Check the membership and export delta against authenticated review decisions."""

from collections import defaultdict
import json
from pathlib import Path

from .candidate_annotations import _group, _records, apply_rules, ledger_for, with_genotype
from .candidate_artifacts import ArtifactError, require
from .candidate_state import sha
from .core import accession, read_ictv, records
from .metadata import accession_filename, fields, group_name, species_name

MISMATCH = "Changes do not match the submitted review request"


class UnrequestedAdditions(ArtifactError):
    """The candidate refresh would also admit records outside this decision."""


def _record_hash(record):
    return sha("\n".join(record).encode("ascii"))


def _sources(repo, genus, previous, accepted, files, sources, new_folders):
    folders, existing = defaultdict(set), {}
    for name in files:
        if not name.startswith("src/db_") or name.startswith("src/db_Group") or not name.endswith(".fasta"):
            continue
        path = Path(name)
        folders[path.parent.name].add(path.parent)
        acc = path.name.split(".")[0]
        if acc in accepted:
            require(acc not in existing, MISMATCH)
            existing[acc] = path
    created = set()
    paths = {}
    for acc, (seq, host, species) in accepted.items():
        if acc in previous:
            path = existing.get(acc)
            require(path and host is None and species is None
                    and previous[acc]["status"] in {"review", "eligible"}
                    and previous[acc]["sequence_sha256"] == sha(seq.encode()), MISMATCH)
            row, = records((repo.root / path).read_text())
            require(accession(row[0]) == acc and row[1] == seq, MISMATCH)
        else:
            require(acc not in existing and host and species, MISMATCH)
            if acc in new_folders:
                folder = new_folders[acc]
                require(not folders[species] and folder.name == species, MISMATCH)
            else:
                require(len(folders[species]) == 1, MISMATCH)
                folder, = folders[species]
            filename = accession_filename(repo, acc, host)
            require(filename, MISMATCH)
            path = folder / filename
            require(str(path) in sources and str(path) not in files
                    and (repo.root / path).read_bytes() == f">{acc}\n{seq}\n".encode("ascii"), MISMATCH)
            created.add(str(path))
        require(len(path.parts) == 4 and path.parts[1].startswith("db_" + genus + "-"), MISMATCH)
        paths[acc] = path
    require(len(sources) == len(created) and set(sources) == created, MISMATCH)
    return paths


def _check_exports(original, current, admitted, excluded):
    old, new = original["files"], current["files"]
    before = _records(old["all_sequences.fasta"])
    after = _records(new["all_sequences.fasta"])
    reps = _records(old["representatives.fasta"])
    final = _records(new["representatives.fasta"])
    outside = after.keys() - before.keys() - admitted
    if outside:
        names = ", ".join(sorted(outside)[:12])
        raise UnrequestedAdditions(
            f"{MISMATCH}. Unexpected additions ({len(outside)}): {names}. "
            "No decisions were committed. Check these records in the registry. "
            "If intended, run representatives for this genus, then reload Review and resubmit open decisions."
        )
    require(not (admitted & before.keys()) and after.keys() == (before.keys() - excluded) | admitted
            and all(after.get(k) == row for k, row in before.items() if k not in excluded), MISMATCH)
    retained = {k: v for k, v in reps.items() if k not in excluded}
    require(all(final.get(k) == row for k, row in retained.items())
            and final.keys() - retained.keys() <= admitted and not (excluded & final.keys()), MISMATCH)
    prior = json.loads(old["tree_snapshot.json"])
    tree = json.loads(new["tree_snapshot.json"])
    omitted = [r for r in prior.get("omitted_records", []) if r["accession"] not in admitted
               and (r["accession"] not in excluded or r["reason"] == "curation_hold")]
    require(tree == dict(prior, omitted_records=omitted, groups=tree["groups"],
                         sha256=tree["sha256"], representatives=sorted(final)), MISMATCH)
    return after, final


def verify_members(repo, original, current, accepted, excluded, files, sources, *, new_folders=None):
    genus = original["state"]["genus"]
    previous = json.loads(original["files"]["members.json"])
    members = json.loads(current["files"]["members.json"])
    excluded = set(excluded)
    require(not accepted.keys() & excluded and members.keys() == previous.keys() | accepted.keys(), MISMATCH)
    admitted = {k for k in accepted if previous.get(k, {}).get("status") != "eligible"}
    paths = _sources(repo, genus, previous, accepted, files, sources, new_folders or {})
    after, final = _check_exports(original, current, admitted, excluded)
    ledger = ledger_for(genus, original)
    source = dict(after)
    ictv = read_ictv(repo.src) if admitted - previous.keys() else {}
    for acc, old in previous.items():
        if acc not in admitted:
            expected = dict(old, status="excluded") if acc in excluded else old
            require(members[acc] == expected, MISMATCH)
    for acc in admitted:
        seq, host, _ = accepted[acc]
        header, exported = after[acc]
        tags = fields(header)
        folder = paths[acc].parent
        leader = members[acc].get("representative")
        require(leader in final and (leader == acc) == (acc in final)
                and (acc not in final or final[acc] == after[acc]), MISMATCH)
        parent = fields(final[leader][0])
        require(exported == seq and tags["GENUS"] == genus
                and tags["GROUP"] == group_name(genus, folder.parent.name)
                and tags["SPECIES"] == species_name(genus, folder.name)
                and parent["GENUS"] == genus and _group(parent) == _group(tags)
                and parent["SPECIES"] == tags["SPECIES"]
                and members[acc] == dict(status="eligible", sequence_sha256=sha(seq.encode()),
                                         record_sha256=_record_hash(after[acc]), representative=leader), MISMATCH)
        if acc in previous:
            if _record_hash(after[acc]) != previous[acc]["record_sha256"]:
                source[acc] = with_genotype(after[acc], "n/a")
            require(_record_hash(source[acc]) == previous[acc]["record_sha256"], MISMATCH)
        else:
            require(header.startswith(acc + ",") and tags["HOST"] == host
                    and tags["ICTV"] == str(ictv.get(folder.name)), MISMATCH)
            source[acc] = with_genotype(after[acc], "n/a")
    if ledger["rules"] or ledger.get("hosts") or "inherited" in ledger:
        source, reps, ledger = apply_rules(genus, source, final, members, ledger)
        require(reps == final, MISMATCH)
    require(source == after and ledger_for(genus, current) == ledger
            and ("annotations.json" in original["files"]) == ("annotations.json" in current["files"]), MISMATCH)
    review = json.loads(current["files"]["review.json"])
    require(current["state"]["counts"] == dict(
        open_review=sum(row["status"] == "open" for row in review["records"].values()),
        representatives=len(final), tree_sequences=len(after),
        eligible_sequences=sum(m["status"] == "eligible" for m in members.values())), MISMATCH)


def verify_batch(repo, original, current, decision, before, after, files, sources):
    from .no_hit_review import split_target, verify_assignment
    from .review_batch import replay_batch

    ledger, entries, accepted, excluded = replay_batch(repo, original, current, decision, before)
    require(json.loads(current["files"]["review.json"]) == ledger and entries == after, MISMATCH)
    genus = original["state"]["genus"]
    new_folders = {}
    for item in decision["decisions"]:
        if item["action"] != "release":
            continue
        row = ledger["records"][item["review_id"]]
        acc = row["accession"]
        if row["reasons"] == ["no_hit"]:
            group, species, host = split_target(genus, item["species"])
            verify_assignment(genus, current, item, row)
            new_folders[acc] = Path("src") / f"db_{genus}-{group}" / species
        else:
            species, host = item["species"], row["recombination"]["host"]
        require(acc in accepted and accepted[acc][1:] == (host, species), MISMATCH)
    verify_members(repo, original, current, accepted, excluded, files, sources, new_folders=new_folders)
