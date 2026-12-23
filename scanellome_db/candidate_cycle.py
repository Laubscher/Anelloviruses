"""Incremental local/CI orchestration for persistent per-genus candidates."""

from contextlib import ExitStack
import csv
import json
from pathlib import Path
import shutil
import tempfile

from . import ictv_representatives as exemplars
from . import curation_clusters
from .beta_merges import approved_merge
from .representative_swap import approved_swap
from .acquisition import collect
from .application import apply_run
from .candidate_annotations import (
    apply_rules, finalize_export_metadata, ledger_for, normalize_candidate_group, published_compatible, source_metadata,
)
from .candidate_state import (
    GenerationBase, candidate_lease, empty_review, filtered_tree_files, install_candidate, json_bytes, load_candidate,
    observe_review, open_holds, recover_candidates, repository, review_table, sample_file, sha, snapshot_files,
    supersede_no_hits, tree_groups,
)
from .config import GENERA, GROUPS, UNCLASSIFIED, select_genera, source_fingerprint
from .core import accession, atomic_bytes, read_fasta, read_ictv, records, write_tsv
from .metadata import annotated_records, database_records, previous, version as parse_version
from .start_revision import apply_pending, archive_starts, compatible_revision, guard_revisions, pending_links, revision_hold
from .pipeline import review as prepare_review
from .registry import BLOCKED, parse
from .representatives import build_representatives
from .representative_review import fasta_bytes
from .sample_metadata import read_samples
from .visualization.protein import ORF1Error, translate_preview


def _read(path):
    return json.loads(Path(path).read_text())


def _save(path, value):
    atomic_bytes(Path(path), json_bytes(value))


def _tracked_inputs(repo):
    from .identity_store import tracked_files
    paths = list(repo.src.glob("db_*/*/*.fasta"))
    paths.extend(tracked_files(repo.root))
    paths.append(repo.root / exemplars.POLICY)
    paths.append(repo.root / "mirror/family.tsv")
    paths += list((repo.root / "mirror/external_genera").glob("*.fasta"))
    paths += [p for p in (repo.root / "curation/unclassified").rglob("*") if p.is_file()]
    paths.append(repo.root / "config/unclassified_placements.json")
    paths += [repo.src / "accessions.tsv", repo.src / "accessions.json", repo.src / "lookUpTable/ICTV.csv"]
    paths += [p for p in (repo.root / "candidates").glob("*/*") if p.is_file()]
    paths += [p for p in (repo.root / "candidates").glob("*/sequences/*.fasta") if p.is_file()]
    paths += list((repo.root / ".github/requests/review-ignored").glob("*/*.json"))
    return {p.relative_to(repo.root).as_posix(): sha(p.read_bytes()) for p in paths if p.is_file()}


def _completion_digest(output, inputs, metadata, snapshot):
    """Bind a reusable result to the post-cycle repository and its exported files."""
    reports = [output / "cycle.json", output / "changed-files.json"]
    if (output / "Unclassified.fasta").is_file():
        reports.append(output / "Unclassified.fasta")
    for pattern in ("*.fasta", "run.json", "summary.tsv", "member_links.tsv"):
        reports.extend((output / "representatives").glob("*/" + pattern))
    reports.extend((output / "representatives").glob("*/identities/*"))
    reports.extend((output / "input/mirror").glob("*"))
    reports.extend((output / "input/external_genera").glob("*"))
    reports.extend(p for p in (output / "genus_preclassification").rglob("*") if p.is_file())
    for name in ("family_survey.tsv", "history_only.tsv"):
        reports.extend((output / "input").glob(name))
    for pattern in ("group_preclassification.tsv", "group_guides/*.json"):
        reports.extend(output.glob("review*/reports/" + pattern))
    exports = {p.relative_to(output).as_posix(): sha(p.read_bytes()) for p in reports}
    supplied = ({p.name: sha(p.read_bytes()) for p in snapshot.iterdir() if p.is_file()}
                if snapshot is not None else None)
    return sha(json_bytes([inputs, metadata, exports, supplied]))


def _record_hash(record):
    return sha((record[0] + "\n" + record[1]).encode())


def _reviews(repo, genus, bundle):
    review = json.loads(bundle["files"]["review.json"]) if bundle else empty_review(genus)
    sequences = {k: v for k, v in bundle["files"].items() if k.startswith("sequences/")} if bundle else {}
    return review, sequences


def _observations(snapshot, run):
    """Retain source fingerprints and all extracted alternatives for holds."""
    if snapshot is None or run is None:
        return {}
    screen = run / "reports/held_orf1.json"
    details = _read(screen) if screen.is_file() else {}
    decisions = {}
    with (run / "reports/decisions.tsv").open(newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["status"] in {"review", "deferred", "excluded", "processed"}:
                decisions[(row["genus"], accession(row["accession"]))] = row
    found = {}
    from .screening import source_inventory
    if (snapshot / source_inventory.MANIFEST).is_file():
        index = source_inventory.load(snapshot, _read(snapshot / "snapshot.json"))
        origin = sha((run / "run.json").read_bytes())
        for name, rows in index.items():
            genus = name.split(".")[0]
            for header, source in rows.items():
                key = accession(header)
                item = decisions.get((genus, key))
                if item:
                    found.setdefault(genus, []).append(dict(accession=key, sequence=None, source=source,
                        reasons=[item["reason"]], origin=origin, header=header, kind="download"))
    paths = [(p, "download") for p in snapshot.glob("*.fasta")]
    paths += [(p, "orf1") for p in (run / "reports/orf").glob("*/*.fasta")]
    for path, kind in paths:
        genus = path.parent.name if kind == "orf1" else path.name.split(".")[0]
        for header, sequence in read_fasta(path):
            key = accession(header)
            if (genus, key) not in decisions:
                key = key.split("_candidate", 1)[0]
            item = decisions.get((genus, key))
            if item is not None:
                observation = dict(accession=key, sequence=sequence, reasons=[item["reason"]], origin=sha((run / "run.json").read_bytes()), header=header, kind=kind)
                if kind == "orf1" and key in details:
                    observation["recombination"] = details[key]
                found.setdefault(genus, []).append(observation)
    return found


def _sample_batches(samples, accepted, observations):
    """Route each source version to its destination candidate or review queue."""
    destinations = {row["accession"]: genus for genus, rows in observations.items() for row in rows}
    destinations.update(accepted)
    batches = {}
    for key, sample in samples.items():
        genus = destinations.get(accession(key))
        if genus is not None:
            batches.setdefault(genus, {})[key] = sample
    return batches


def _persist_unclassified(repo, observations, samples=None, *, retries=(), survey=None):
    folder = repo.root / "candidates" / UNCLASSIFIED
    if any(p.is_symlink() for p in (folder, *folder.parents)):
        raise ValueError("Review queue cannot have symbolic link ancestors")
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "review.json"
    ledger = _read(path) if path.exists() else empty_review(UNCLASSIFIED)
    registry = parse(repo.history.read_bytes()) if retries else {}
    supersede_no_hits(ledger, retries, observations, registry)
    sequences = {}
    for observation in observations:
        key = _observe(ledger, sequences, observation)
        if observation["accession"] in retries:
            entry = registry[observation["accession"]]
            row = ledger["records"][key]
            if row["status"] == "open" and entry.status == "excluded":
                row.update(status="rejected", resolution=dict(registry_reason=entry.reason, registry_source=entry.source))
    if survey:
        from .screening.host_review import intake, remember_versions
        snapshot, info = survey
        samples = (samples or {}) | intake(repo, snapshot, info, ledger, sequences)
        remember_versions(ledger, info)
    from .review_privacy import minimize
    minimize(ledger, sequences)
    for name, data in sequences.items():
        target = folder / name
        target.parent.mkdir(parents=True, exist_ok=True)
        if target.exists() and target.read_bytes() != data:
            raise ValueError("Unclassified review sequence changed")
        atomic_bytes(target, data)
    if samples:
        target = folder / "samples.json"
        if target.is_symlink():
            raise ValueError("Invalid review sample file")
        atomic_bytes(target, sample_file(target.read_bytes() if target.exists() else b"{}", samples))
    atomic_bytes(folder / "review.json", json_bytes(ledger))
    atomic_bytes(folder / "review.tsv", review_table(ledger))

def _observe(ledger, sequences, observation):
    entry = observation.copy()
    result = entry.pop("recombination", None)
    key = observe_review(ledger, sequences, **entry)
    if result is not None:
        row = ledger["records"][key]
        if row["sequence_sha256"] != result["sequence_sha256"]:
            raise ValueError("Review ORF1 differs from the screened sequence")
        row["recombination"] = result
    return key


def _close_transfers(repo, routes, accepted, generation_bases):
    """Close the originating observations only after a confirmed integration."""
    moved = {a: accepted[a] for a in routes if a in accepted}
    if not moved:
        return
    entries = parse(repo.history.read_bytes())
    for key in moved:
        if key not in entries or entries[key].status != "integrated" or not entries[key].in_database:
            raise ValueError("Unconfirmed genus transfer: " + key)
    for genus in GENERA.values():
        if not (repo.root / "candidates" / genus / "state.json").is_file():
            continue
        bundle = load_candidate(repo, genus)
        review, sequences = _reviews(repo, genus, bundle)
        changed = False
        for row in review["records"].values():
            key = row["accession"]
            if (key in moved and row["status"] == "open" and row.get("registry_status_at_hold") == "deferred"
                    and len(row["reasons"]) == 1 and row["reasons"][0].split("=")[0] == "other_genus"):
                row.update(status="superseded", resolution=dict(action="genus_transfer",
                           target_genus=moved[key], via=routes[key]))
                changed = True
        if changed:
            generation_bases.setdefault(genus, GenerationBase.capture(bundle))
            state, files = bundle["state"], bundle["files"]
            counts = dict(state["counts"], open_review=sum(r["status"] == "open" for r in review["records"].values()))
            updated, _ = snapshot_files(repo, genus, files["representatives.fasta"],
                json.loads(files["members.json"]), review, sequences, version=state["target_version"],
                counts=counts, previous=bundle, generation_base=generation_bases[genus])
            install_candidate(repo, genus, updated, expected_state_hash=bundle["state_sha256"])


def _default_version(repo, genus):
    label = previous(repo, genus).stem[len(genus) + 1:]
    pending = []
    for path in (repo.root / "config/representatives" / genus).glob("*/review.json"):
        try:
            if parse_version(path.parent.name) > parse_version(label):
                pending.append(path.parent.name)
        except ValueError:
            continue
    if pending:
        return max(pending, key=parse_version)
    year, minor, _ = parse_version(label)
    return f"{year}.{minor + 1}"


def _target_version(repo, genus, published, existing, requested):
    if requested:
        return requested
    if existing and parse_version(existing) > parse_version(published):
        return existing
    return _default_version(repo, genus)


def expanded_update(repo, requested, version):
    """Use the 2026.2 route for explicit versions and for matching auto targets."""
    if version:
        return parse_version(version)[:2] >= (2026, 2)
    for genus in requested:
        if genus == UNCLASSIFIED:
            continue
        published = previous(repo, genus).stem[len(genus)+1:]
        bundle = load_candidate(repo, genus)
        existing = bundle["state"]["target_version"] if bundle else None
        if parse_version(_target_version(repo, genus, published, existing, None))[:2] >= (2026, 2):
            return True
    return UNCLASSIFIED in requested


def _ignored(repo, genus, bundle, version):
    published = previous(repo, genus).stem[len(genus) + 1:]
    target = _target_version(repo, genus, published, bundle["state"]["target_version"], version)
    path = repo.root / ".github/requests/review-ignored" / genus / (target + ".json")
    if any(p.is_symlink() for p in (path, *path.parents)):
        raise ValueError("Unsupported link in ignored reviews")
    if not path.exists():
        return ()
    if not path.is_file() or path.stat().st_size > 1024 * 1024:
        raise ValueError("Unsupported ignored review file")
    from .candidate_actions import ignored_accessions
    return ignored_accessions(_read(path), genus, target)


def _tree_snapshot(current, final, members, published_path, review, sequences, previous_bundle=None):
    """Freeze eligible source records and retained representative variants for trees."""
    proposed = {a: record for a, record in current.items() if members[a]["status"] == "eligible"}
    proposed.update(final)
    previous_omissions = json.loads(previous_bundle["files"]["tree_snapshot.json"]).get("omitted_records", []) if previous_bundle and "tree_snapshot.json" in previous_bundle["files"] else []
    open_errors = {(row["accession"], row["sequence_sha256"], reason)
                   for row in review["records"].values() if row["status"] == "open" and "orf1" in row["kinds"]
                   for reason in row["reasons"] if reason.startswith("candidate_tree:")}
    selected, omitted = {}, []
    for row in previous_omissions:
        key = row["accession"]
        if key in proposed:
            continue
        if row.get("reason") == "curation_hold":
            omitted.append(row)
        elif key in current and members[key]["status"] == "review" and (
                key, members[key]["sequence_sha256"], "candidate_tree:" + row["reason"]) in open_errors:
            omitted.append(row)
    for key, record in sorted(proposed.items()):
        try:
            translate_preview(record[1], key)
        except ORF1Error as exc:
            omitted.append(dict(accession=key, reason=exc.code, detail=str(exc)))
            observe_review(review, sequences, accession=key, sequence=record[1], reasons=["candidate_tree:" + exc.code],
                           origin=_record_hash(record), header=record[0], kind="orf1")
            if key not in final:
                members[key]["status"] = "review"
        else:
            selected[key] = record
    data = fasta_bytes(selected)
    descriptor = dict(
        schema="scanellome-candidate-tree-snapshot-v1", fasta="candidate_sequences.fasta",
        sha256=sha(data), representatives=sorted(final),
        published_representatives=sorted(accession(h) for h, _ in read_fasta(published_path)),
        published_fasta_sha256=sha(published_path.read_bytes()), omitted_records=sorted(omitted, key=lambda row: row["accession"]), groups=tree_groups(selected.values()),
    )
    return {"all_sequences.fasta": data, "tree_snapshot.json": json_bytes(descriptor)}, len(selected)


def _reviewed_baseline(review, protected, published):
    """Accept only corrections tied to an archived version of the published record."""
    for change in review.get("decisions", ()):
        if change.get("action") != "correct_orf1" or not change.get("was_representative"):
            continue
        key = change["accession"]
        if key not in published or key not in protected:
            continue
        header, original = published[key]
        corrected = protected[key][1]
        if original == corrected or sha(original.encode()) != change["sequence_sha256"]:
            continue
        source = review["records"].get(change["review_id"], {})
        if (source.get("accession") == key and source.get("resolution") == change
                and source.get("status") == "superseded" and source.get("sequence_sha256") == change["sequence_sha256"]
                and sha(corrected.encode()) == change["revised_sha256"]):
            published[key] = (header, corrected)


def _correct_representative(repo, genus, change, protected, ledger):
    from .start_revision import source_file

    key = change["accession"]
    header, old = protected[key]
    path, _, revised = source_file(repo, genus, key)
    if (sha(old.encode()) != change["sequence_sha256"] or sha(revised.encode()) != change["revised_sha256"]
            or path.relative_to(repo.root).as_posix() != change["path"]):
        raise ValueError("Representative correction does not match the reviewed record")
    protected[key] = (header, revised)
    for label in ("rules", "applied", "hosts", "ictv_corrections", "species_corrections"):
        rule = ledger.get(label, {}).get(key)
        if rule and rule["sequence_sha256"] == change["sequence_sha256"]:
            rule["sequence_sha256"] = change["revised_sha256"]


def _build_genus(repo, genus, output, *, requested_version, threads, observations, review_edit=None,
                 samples=None, retries=(), automatic_review=None, automatic_start_update=False,
                 generation_base=None, update=False):
    bundle = load_candidate(repo, genus)
    generation_base = generation_base or GenerationBase.capture(bundle)
    initial_hash = bundle["state_sha256"] if bundle else None
    published_path = previous(repo, genus)
    published = published_path.stem[len(genus) + 1:]
    existing_target = bundle["state"]["target_version"] if bundle else None
    target = _target_version(repo, genus, published, existing_target, requested_version)
    if parse_version(target) <= parse_version(published):
        raise ValueError("Candidate version must be later than the latest published genus version")
    if bundle and parse_version(target) < parse_version(bundle["state"]["target_version"]):
        raise ValueError("Candidate target version cannot decrease")
    bootstrap = bundle is None and (repo.root / "config/representatives" / genus / target / "review.json").exists()
    historical = set()
    if not bundle and not bootstrap and (review_edit is not None or not observations):
        from .candidate_review import published_members
        historical = published_members(repo, genus, published_path, published)
    review, sequences = _reviews(repo, genus, bundle)
    if automatic_review is not None and review_edit is None:
        review = automatic_review
    restored = {}
    returning = set()
    if review_edit is not None:
        for acc, history in review.get("start_revisions", {}).items():
            prior_edit = history[-1]
            current_edit = review_edit["start_revisions"][acc][-1]
            if (prior_edit["status"] == "pending" and prior_edit.get("was_representative")
                    and current_edit["status"] == "accepted"
                    and current_edit["request_id"] == prior_edit["request_id"]):
                returning.add(acc)
        restored = {a: row for a, row in review.get("withdrawn", {}).items() if a not in review_edit.get("withdrawn", {})}
        review = review_edit
        archive_starts(repo, genus, review, sequences)
    registry = parse(repo.history.read_bytes())
    from .genus_queue import automatic_partial
    for row in review["records"].values():
        prior = registry.get(row["accession"])
        if (automatic_partial(row) and prior and prior.source == "apply"
                and (prior.status != "excluded" or prior.reason != row["reasons"][0])):
            row.update(status="superseded", resolution=dict(
                action="retry_partial", previous=row["resolution"], registry_status=prior.status,
                registry_reason=prior.reason))
    supersede_no_hits(review, retries, observations, registry)
    for observation in observations:
        key = _observe(review, sequences, observation)
        review["records"][key].setdefault("registry_status_at_hold", registry.get(observation["accession"]).status if observation["accession"] in registry else None)
    if observations:
        from .review_reasons import normalize_review
        normalize_review(review, registry)
    protected_path = repo.root / "candidates" / genus / "representatives.fasta" if bundle else previous(repo, genus)
    protected = annotated_records(protected_path, ictv=read_ictv(repo.src))
    previous_tree = curation_clusters.snapshot(bundle["files"]) if bundle else {}
    provisional = {key: protected.pop(key) for key in sorted(curation_clusters.leaders(previous_tree))}
    for acc, row in restored.items():
        if row.get("header"):
            path, = [
                p for p in repo.src.glob(f"db_{genus}*/*/*.fasta") if p.name.split(".")[0] == acc]
            protected[acc] = (row["header"], read_fasta(path)[0][1])
    ledger = ledger_for(genus, bundle)
    corrected = False
    if review_edit and review_edit.get("decisions"):
        last = review_edit["decisions"][-1]
        if (last.get("action") == "correct_orf1" and last.get("was_representative")
                and last.get("expected_state_sha256") == bundle["state_sha256"]):
            _correct_representative(repo, genus, last, protected, ledger)
            corrected = True
    published_records = dict(protected)
    metadata_history = source_metadata(protected, ledger)
    if bundle:
        ictv = read_ictv(repo.src)
        published_records = annotated_records(published_path, ictv=ictv)
        _reviewed_baseline(review, protected, published_records)
        baseline_members = json.loads(bundle["files"]["members.json"])
        former = {a: row for a, row in published_records.items()
                  if exemplars.replaced(a, row, protected, baseline_members, review, restored)
                  or approved_merge(a, row, protected, baseline_members, review)
                  or approved_swap(a, row, protected, baseline_members, review)}
        metadata_history.update(former)
        exemplar_species = {}
        if any("split_exemplar" in row for row in ledger.get("species_corrections", {}).values()):
            exemplar_species = {key: row["ictv_species"].replace(" ", "_", 1)
                                for key, row in exemplars.exemplar_rows(repo.root).items() if row["genus"] == genus}
        conflicts = [
            a for a, record in published_records.items()
            if not published_compatible(a, record, protected.get(a), ledger, ictv=ictv,
                                        exemplar_species=exemplar_species)
            and (a not in registry or registry[a].status != "excluded")
            and not compatible_revision(review, a, record, protected.get(a), registry.get(a))
            and a not in former
        ]
        if conflicts:
            raise ValueError("Published representatives differ from the current candidate baseline; review before continuing: " + ", ".join(conflicts[:12]))
    current, _ = database_records(repo, genus, metadata_history, preview_labels={})
    source_records = current
    has_annotations = ledger["rules"] or ledger.get("hosts") or "inherited" in ledger
    if has_annotations:
        current, _, _ = apply_rules(genus, source_records, protected, json.loads(bundle["files"]["members.json"]),
                                    ledger, stable_only=True, fresh_source=True)
    for row in review["records"].values():
        source = current.get(row["accession"])
        status = registry.get(row["accession"])
        if "recombination" in row and row["status"] == "open" and status and status.status == "integrated":
            raise ValueError("Resolve the pending multiple assignment before integration")
        if revision_hold(review, row, status):
            continue
        if row["status"] == "open" and status and status.status == "excluded":
            row.update(status="rejected", resolution=dict(registry_reason=status.reason, registry_source=status.source))
        if row["status"] != "open" or not source:
            continue
        if "orf1" not in row["kinds"]:
            if row.get("registry_status_at_hold") != "integrated" and status and status.status == "integrated":
                row["status"] = "validated"
            continue
        if sha(source[1].encode()) != row["sequence_sha256"]:
            row["status"] = "superseded"
        elif row.get("registry_status_at_hold") in {"review", "deferred", "excluded"} and registry.get(row["accession"]) and registry[row["accession"]].status == "integrated":
            row["status"] = "validated"
    approved = {row["accession"] for row in review["records"].values() if row["status"] == "validated" and row["accession"] in current and sha(current[row["accession"]][1].encode()) == row["sequence_sha256"]}
    approved.update(historical)
    approved.update(restored)
    if bundle:
        for acc, member in json.loads(bundle["files"]["members.json"]).items():
            if (acc in current and member["status"] == "eligible"
                    and member.get("sequence_sha256") == sha(current[acc][1].encode())):
                approved.add(acc)
    # Persist curation changes before optional clustering/tool work can fail.
    old_review = bundle["files"]["review.json"] if bundle else json_bytes(empty_review(genus))
    if review_edit is None and not bootstrap and (bundle is not None or json_bytes(review) != old_review):
        keep = {a: row for a, row in protected.items() if not registry.get(a) or registry[a].status != "excluded"}
        # A checkpoint must keep the last complete provisional clustering intact.
        keep.update(provisional)
        prior_members = json.loads(bundle["files"]["members.json"]) if bundle else {}
        blocked = {a for a, entry in registry.items() if entry.status == "excluded" or (entry.status in BLOCKED and a not in keep)}
        blocked.update(a for a, digest in open_holds(review) if a not in keep and a in prior_members and prior_members[a].get("sequence_sha256") == digest)
        for key in blocked & prior_members.keys():
            prior_members[key]["status"] = "excluded" if key in registry and registry[key].status == "excluded" else "review"
        if bundle and "tree_snapshot.json" in bundle["files"]:
            blocked.difference_update(json.loads(bundle["files"]["tree_snapshot.json"]).get("curation_overlay", ()))
        tree_files = filtered_tree_files(bundle, blocked)
        if tree_files:
            descriptor = json.loads(tree_files["tree_snapshot.json"])
            descriptor["representatives"] = sorted(keep)
            tree_files["tree_snapshot.json"] = json_bytes(descriptor)
        counts = dict(representatives=len(keep), eligible_sequences=sum(row.get("status") == "eligible" for row in prior_members.values()), open_review=sum(row["status"] == "open" for row in review["records"].values()))
        if tree_files:
            counts["tree_sequences"] = len(records(tree_files["all_sequences.fasta"].decode()))
        held_keys = {row["accession"] for row in observations}
        held_samples = {key: row for key, row in (samples or {}).items() if accession(key) in held_keys}
        files, changed = snapshot_files(repo, genus, fasta_bytes(keep), prior_members, review, sequences, version=existing_target or target, counts=counts, previous=bundle, tree_files=tree_files, samples=held_samples,
                                        generation_base=generation_base)
        if changed:
            bundle = install_candidate(repo, genus, files, expected_state_hash=bundle["state_sha256"] if bundle else None)
    held = {a for a, digest in open_holds(review) if a in current and sha(current[a][1].encode()) == digest and a not in protected}
    members = json.loads(bundle["files"]["members.json"]) if bundle else {}
    # A manual review must not also refresh previously excluded registry releases.
    # Keep their exact candidate membership until the next regular refresh.
    pending_releases = set()
    use_matrix = parse_version(target)[:2] >= (2026, 2)
    regular_refresh = review_edit is None or (automatic_start_update and use_matrix)
    if not regular_refresh and review_edit and bundle and review.get("decisions"):
        decision = review["decisions"][-1]
        if (decision.get("action") in {"review_batch", "accept_review", "exclude"}
                and decision.get("expected_state_sha256") == bundle["state_sha256"]):
            pending_releases = {
                acc for acc, member in members.items()
                if member["status"] == "excluded" and acc not in protected and acc in current
                and acc in registry and registry[acc].status == "integrated"
                and registry[acc].reason == "manual_release" and registry[acc].in_database
                and member["record_sha256"] == _record_hash(current[acc])
            }
            held.update(pending_releases)
    waiting = {}
    for key, (leader, digest) in pending_links(review).items():
        if key in current and registry.get(key) and registry[key].status == "integrated" and key not in held:
            if (sha(current[key][1].encode()) != digest or key in protected
                    or not registry.get(leader) or registry[leader].reason != "start_revision_pending"):
                raise ValueError("Pending cluster changed during start review: " + key)
            waiting[key] = leader
    promotions = {}
    if regular_refresh and not bootstrap:
        blocked_keys = held | set(waiting) | set(review.get("withdrawn", {})) | returning
        blocked_keys.update(key for key, history in review.get("start_revisions", {}).items()
                            if history[-1]["status"] == "pending")
        blocked_keys.update(row["accession"] for row in review["records"].values() if row["status"] == "open")
        promotions = exemplars.plan(repo.root, genus, current, protected, members, registry, blocked_keys, ledger)
    displaced = {old for old in promotions.values() if old}
    active_protected = {a for a in protected if not registry.get(a) or registry[a].status != "excluded"}
    selected = [a for a, record in current.items() if a not in protected and a not in waiting and (
        a in promotions or members.get(a, {}).get("representative") in displaced
        or members.get(a, {}).get("record_sha256") != _record_hash(record)
        or members.get(a, {}).get("representative") not in active_protected
    )]
    output.parent.mkdir(parents=True, exist_ok=True)
    with ExitStack() as resources:
        temporary = resources.enter_context(tempfile.TemporaryDirectory(prefix="candidate-select-", dir=output.parent))
        staged = Path(temporary) / "export"
        if genus not in GROUPS:
            normalized = {key: normalize_candidate_group(record) for key, record in protected.items()}
            corrected = corrected or normalized != protected
            protected = normalized
        if restored or corrected or provisional:
            protected_path = Path(temporary) / "restored.fasta"
            protected_path.write_bytes(fasta_bytes(protected))
        result = build_representatives(
            repo, genus, staged, release=target, previous_fasta=protected_path,
            waiting_members=set(waiting), returning_representatives=returning,
            exemplar_promotions=promotions,
            previous_links={k: m.get("representative") for k, m in members.items()
                            if m.get("representative") in displaced},
            accessions=None if bootstrap else selected, threads=threads, candidate_mode=True, held_accessions=held, bootstrap_review=bootstrap, approved_accessions=approved, metadata_history=metadata_history,
        )
        with (staged / "candidate_holds.tsv").open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                acc = row["accession"]
                header, sequence = current[acc]
                key = observe_review(review, sequences, accession=acc, sequence=sequence, reasons=["terminal_qc:" + row["reason"]], origin=sha((staged / "precluster_review.tsv").read_bytes()), header=header, kind="orf1")
                review["records"][key].setdefault("registry_status_at_hold", registry.get(acc).status if acc in registry else None)
        final_path = staged / f"{genus}_{target}.fasta"
        final = annotated_records(final_path)
        with (staged / "precluster_review.tsv").open(newline="") as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                acc = row["accession"]
                if acc in final or acc in approved or acc not in current or row["source"] == "previous":
                    continue
                header, sequence = current[acc]
                key = observe_review(review, sequences, accession=acc, sequence=sequence,
                                     reasons=["terminal_qc:" + row["status"]],
                                     origin=sha((staged / "precluster_review.tsv").read_bytes()), header=header, kind="orf1")
                review["records"][key].setdefault("registry_status_at_hold", registry.get(acc).status if acc in registry else None)
        holds = {a for a, digest in open_holds(review) if a in current and sha(current[a][1].encode()) == digest and a not in protected}
        decisions = {}
        with (staged / "decisions.tsv").open(newline="") as stream:
            decisions = {row["accession"]: row for row in csv.DictReader(stream, delimiter="\t")}
        next_members = {}
        for acc, record in current.items():
            if acc in pending_releases:
                next_members[acc] = dict(members[acc])
                continue
            old = members.get(acc, {})
            leader = acc if acc in final else decisions.get(acc, {}).get("final_representative", old.get("representative"))
            status = "review" if acc in holds else "eligible"
            if acc not in final and acc in registry and registry[acc].status in {"excluded", "review", "deferred"}:
                status = "excluded" if registry[acc].status == "excluded" else "review"
            next_members[acc] = dict(record_sha256=_record_hash(record), sequence_sha256=sha(record[1].encode()), representative=leader, status=status)
        for key, leader in waiting.items():
            if next_members[key]["status"] == "eligible":
                if key in final or leader in final:
                    raise ValueError("Unexpected replacement during start revision")
                next_members[key].update(representative=None, pending_representative=leader)
        # A normal update can also queue or resolve automatic start revisions.
        # Keep targeted curator edits and frozen selections scoped to their decision.
        inherit = regular_refresh and use_matrix and not bootstrap
        link_summary = {}
        if inherit:
            from .candidate_links import rank_members
            from .identity_store import PairArchive, catalogue
            archive = resources.enter_context(PairArchive(repo.root, genus))
            pending_reps = {key for key, history in review.get("start_revisions", {}).items()
                            if history[-1]["status"] == "pending" and history[-1].get("was_representative")}
            review_links = set()
            link_summary = rank_members(repo.root, genus, source_records, final, next_members, members, staged,
                                        review_links=review_links, pending_representatives=pending_reps, archive=archive)
            for key in review_links:
                next_members[key]["link_review"] = True
            if link_summary["member_link_changes"] and decisions:
                for key, decision in decisions.items():
                    leader = next_members[key].get("representative")
                    if leader and leader != decision["final_representative"]:
                        decision.update(final_representative=leader, decision="closest_representative")
                columns = list(next(iter(decisions.values())))
                write_tsv(staged / "decisions.tsv", columns,
                          [[row[col] for col in columns] for row in decisions.values()])
        else:
            # A narrow edit cannot certify a link left uncertain by the last refresh.
            for key, row in next_members.items():
                if members.get(key, {}).get("link_review") and key not in final:
                    row["link_review"] = True
        if has_annotations or inherit:
            current, final, ledger = apply_rules(genus, source_records, final, next_members, ledger,
                                                 inherit=inherit, fresh_source=True)
            for key, record in current.items():
                next_members[key]["record_sha256"] = _record_hash(record)
            atomic_bytes(final_path, fasta_bytes(final))
        exemplars.remember(review, promotions, published_records, final, next_members)
        tree_files, tree_count = _tree_snapshot(current, final, next_members, published_path, review, sequences, bundle)
        from .genus_overlay import apply_overlay, overlay_samples
        tree_files, tree_count = apply_overlay(repo, genus, tree_files, tree_count, previous=previous_tree)
        projected = curation_clusters.leaders(curation_clusters.snapshot(tree_files))
        if projected:
            raw = curation_clusters.representative_export(final_path.read_bytes(), {}, tree_files)
            atomic_bytes(final_path, raw)
            final = annotated_records(final_path)
        samples = overlay_samples(repo, tree_files, samples)
        if review.get("monitored"):
            from .review_validation import refresh_monitors
            decision = review["decisions"][-1] if review_edit and review.get("decisions") else None
            refresh_monitors(review, {**tree_files, "members.json": next_members,
                                       "representatives.fasta": final_path.read_bytes()},
                             bundle["files"] if bundle else None, decision)
        atomic_bytes(staged / f"{genus}_ALL_{target}.fasta", tree_files["all_sequences.fasta"])
        counts = dict(representatives=len(final), eligible_sequences=sum(row["status"] == "eligible" for row in next_members.values()), tree_sequences=tree_count, open_review=sum(row["status"] == "open" for row in review["records"].values()))
        files, changed = snapshot_files(repo, genus, final_path.read_bytes(), next_members, review, sequences,
                                        version=target, counts=counts, previous=bundle, tree_files=tree_files,
                                        annotations=ledger if ledger["rules"] or "inherited" in ledger or
                                        (bundle and "annotations.json" in bundle["files"]) else None,
                                        samples=samples, generation_base=generation_base, update=update)
        if inherit:
            table = catalogue(genus, files)
            archive.project(table)
            folder = staged / "identities"
            folder.mkdir()
            saved = archive.export(folder, table, files["state.json"])
            _save(folder / "summary.json", dict(saved, genus=genus, **link_summary))
            link_summary["stored_identity_pairs"] = saved["pair_count"]
        atomic_bytes(staged / "candidate_sequences.fasta", tree_files["all_sequences.fasta"])
        manifest = _read(staged / "run.json")
        manifest["candidate_tree"] = json.loads(tree_files["tree_snapshot.json"])
        if provisional or projected:
            summary = manifest["summary"]
            summary["previous_representatives"] += len(provisional)
            summary["final_representatives"] = len(final)
            summary["added_representatives"] += len(projected - provisional.keys())
            summary["removed_representatives"] += len(provisional.keys() - projected)
        manifest["summary"]["all_sequences"] = tree_count
        manifest["summary"]["eligible_sequences"] = counts["eligible_sequences"]
        if link_summary:
            from .align import METHOD
            manifest["member_link_method"] = METHOD
            manifest["summary"].update(link_summary)
        write_tsv(staged / "summary.tsv", list(manifest["summary"]), [list(manifest["summary"].values())])
        _save(staged / "run.json", manifest)
        if changed:
            bundle = install_candidate(repo, genus, files, expected_state_hash=bundle["state_sha256"] if bundle else None)
        assert bundle is not None
        if not changed:
            from .candidate_fasta import sync_export
            sync_export(repo.root, genus, bundle)
        manifest["metadata_sha256"] = repo.metadata_fingerprint()
        _save(staged / "run.json", manifest)
        # The temporary export also feeds the tree consumer.
        if output.exists():
            if not (output / "run.json").is_file():
                raise ValueError("Refusing to replace an unrelated export directory")
            shutil.rmtree(output)
        shutil.copytree(staged, output)
        if (output / f"{genus}_{target}.fasta").read_bytes() != bundle["files"]["representatives.fasta"]:
            raise ValueError("Candidate export differs from persistent representatives")
        if inherit:
            archive.install()
    return dict(genus=genus, version=target, status="ready", generation=bundle["state"]["generation"],
                state_sha256=bundle["state_sha256"], export=str(output), changed=bundle["state_sha256"] != initial_hash)


def candidate_cycle(repo, genera, output, *, version=None, threads=4, email="", input=None, refresh_only=False, resolution=None, ci_stage=None):
    """Apply accepted additions and advance each current candidate independently."""
    repo = repository(repo)
    if ci_stage is not None and (ci_stage not in {"prepare", "classify", "assemble"}
                                 or refresh_only or resolution is not None or input is not None):
        raise ValueError("Invalid update stage")
    requested = select_genera(genera, include_unclassified=not refresh_only)
    selected = [g for g in requested if g != UNCLASSIFIED]
    if resolution is not None and (len(selected) != 1 or not refresh_only or input is not None):
        raise ValueError("A review decision requires one genus and no download")
    if refresh_only and not requested:
        raise ValueError("Unclassified is an acquisition source, not a candidate genus")
    if not requested or threads < 1 or repo.history.name != "accessions.tsv":
        raise ValueError("Select named genera, positive threads and a TSV registry")
    if version:
        parse_version(version)
    output = Path(output).absolute()
    if any(path.is_symlink() for path in (output, *output.parents)):
        raise ValueError("Cycle output cannot have symbolic link ancestors")
    output = output.resolve()
    if any(p.name.startswith("db_") or p.name in {"lookUpTable", "AC_list", ".git"} for p in (output, *output.parents)):
        raise ValueError("Save cycle artifacts outside reference directories")
    if repo.src == output or repo.src in output.parents:
        raise ValueError("Save cycle artifacts outside src")
    if output == repo.root or output.is_relative_to(repo.fasta) or output.is_relative_to(repo.root / "candidates") or output.is_relative_to(repo.root / "identities"):
        raise ValueError("Keep cycle artifacts outside published FASTA and persistent candidates")
    if input is not None:
        input = Path(input).resolve()
        if input == output or output in input.parents or input in output.parents:
            raise ValueError("Keep input snapshot separate from cycle artifacts")
    with candidate_lease(repo) as acquired, ExitStack() as changes:
        if not acquired:
            return dict(schema="scanellome-candidate-cycle-v1", status="skipped", reason="busy", exports=[], changed_files=[])
        recover_candidates(repo)
        output.mkdir(parents=True, exist_ok=True)
        plan_path = output / "cycle-plan.json"
        parameters = dict(genera=requested, version=version, input=str(input) if input else None, refresh_only=refresh_only)
        if resolution is not None:
            parameters["resolution"] = resolution
        if plan_path.exists():
            plan = _read(plan_path)
            if ci_stage:
                required = {"classify": "screened", "assemble": "classified"}.get(ci_stage)
                if not required or plan.get("status") != required or repo.revision() != plan["base_commit"]:
                    raise ValueError("Wrong stage or baseline for this update")
                if (plan["before"] != _tracked_inputs(repo)
                        or plan.get("metadata_sha256") != repo.metadata_fingerprint(include_annotations=False)):
                    raise ValueError("Reference data changed since the first job")
            if plan["parameters"] != parameters:
                raise ValueError("Cycle output belongs to a different request")
            if plan.get("status") == "complete":
                try:
                    actual = _completion_digest(output, _tracked_inputs(repo),
                                                repo.metadata_fingerprint(include_annotations=False), input)
                except OSError as exc:
                    raise ValueError("Completed cycle files are missing. Choose a new output directory.") from exc
                if plan.get("completion_sha256") != actual:
                    raise ValueError("Completed cycle no longer matches its inputs or exports. Choose a new output directory.")
                return _read(output / "cycle.json")
        else:
            if ci_stage in {"classify", "assemble"}:
                raise ValueError("Missing previous update stage")
            if any(output.iterdir()):
                raise ValueError("Choose an empty cycle artifact directory")
            plan = dict(schema="scanellome-candidate-cycle-plan-v1", parameters=parameters, before=_tracked_inputs(repo), status="running", base_commit=repo.revision())
            if ci_stage:
                plan["metadata_sha256"] = repo.metadata_fingerprint(include_annotations=False)
            _save(plan_path, plan)
        expanded = not refresh_only and expanded_update(repo, requested, version)
        collection = {"family_survey": True} if expanded else {}
        if ci_stage == "prepare":
            from .pipeline import prepare_inputs
            collect(repo, requested, output / "input", email=email, **collection)
            prepare_inputs(repo, output / "input", output / "screened", threads)
            from .screening.source_inventory import compact
            compact(output / "input")
            plan["status"] = "screened"
            _save(plan_path, plan)
            return dict(status="screened")
        bootstrap_errors = {}
        generation_bases = {}
        for genus in selected:
            target = version or _default_version(repo, genus)
            if load_candidate(repo, genus) is None and (repo.root / "config/representatives" / genus / target / "review.json").exists():
                try:
                    generation_bases[genus] = GenerationBase()
                    _build_genus(repo, genus, output / "representatives" / genus, requested_version=target, threads=threads, observations=[])
                except (ValueError, RuntimeError, OSError) as exc:
                    bootstrap_errors[genus] = str(exc)
        run = None
        snapshot = input
        samples, accepted, retries = {}, {}, {}
        if not refresh_only:
            snapshot = snapshot or output / "input"
            if not (snapshot / "snapshot.json").exists():
                if ci_stage:
                    raise ValueError("Missing download checkpoint")
                collect(repo, requested, snapshot, email=email, **collection)
            snapshot_info = _read(snapshot / "snapshot.json")
            if set(snapshot_info.get("genera", [])) != set(requested):
                raise ValueError("Input snapshot genera differ from the requested cycle")
            run = output / plan.get("review_directory", "review")
            if ci_stage == "assemble" and (not (run / "run.json").exists()
                    or _read(run / "run.json").get("status") != "prepared"):
                raise ValueError("Missing or incomplete classification checkpoint")
            if ci_stage == "classify" and run.exists():
                raise ValueError("Unexpected previous classification")
            if (run / "run.json").exists() and _read(run / "run.json").get("status") in {"running", "failed"}:
                attempt = plan.get("review_attempt", 1) + 1
                plan.update(review_attempt=attempt, review_directory="review-" + str(attempt))
                _save(plan_path, plan)
                run = output / plan["review_directory"]
            if not (run / "run.json").exists():
                baselines, held = {}, set()
                for genus in GENERA.values():
                    bundle = load_candidate(repo, genus)
                    if bundle:
                        path = repo.root / "candidates" / genus / "representatives.fasta"
                        baselines[genus] = path
                        ledger = json.loads(bundle["files"]["review.json"])
                        hashes = open_holds(ledger)
                        prior_ids = set(annotated_records(path, ictv=read_ictv(repo.src)))
                        for fasta in repo.src.glob(f"db_{genus}*/*/*.fasta"):
                            for header, sequence in read_fasta(fasta):
                                acc = accession(header)
                                if (acc, sha(sequence.encode())) in hashes and acc not in prior_ids:
                                    held.add(acc)
                options = {"prepared_inputs": output / "screened"} if ci_stage == "classify" else {}
                if expanded:
                    options["group_phylogeny"] = True
                prepare_review(repo, snapshot, run, threads=threads, candidate_mode=True,
                               previous_by_genus=baselines, held_accessions=held, **options)
            prepared = _read(run / "run.json")
            for acc in prepared.get("metadata_retries", ()):
                if prepared["genus_queue"].get(acc) != UNCLASSIFIED:
                    raise ValueError("Missing metadata route: " + acc)
                retries.setdefault(UNCLASSIFIED, set()).add(acc)
            if ci_stage == "classify":
                shutil.rmtree(output / "screened")
                plan["status"] = "classified"
                _save(plan_path, plan)
                return dict(status="classified")
            if snapshot_info.get("family_survey"):
                from .screening.inventory_audit import check_history
                from .mirror import verify
                check_history(repo, snapshot, snapshot_info)
                verify(snapshot, snapshot_info)
                from .screening.external_fasta import verify_external
                verify_external(snapshot, snapshot_info)
            samples = read_samples(snapshot)
            apply_run(repo, run)
            effective = _read(run / "run.json")
            for acc, source in effective.get("retry_no_hit", {}).items():
                retries.setdefault(source, set()).add(acc)
            accepted = {p.name.split(".")[0]: p.parents[1].name.removeprefix("db_").split("-")[0]
                        for p in (run / "staging/src").glob("db_*/*/*.fasta")}
            selected = list(dict.fromkeys([*selected, *sorted(set(accepted.values()) & set(GENERA.values()))]))
            _close_transfers(repo, effective.get("genus_queue", {}), accepted, generation_bases)
        observations = _observations(snapshot, run)
        batches = _sample_batches(samples, accepted, observations)
        survey = ((snapshot, snapshot_info) if expanded and UNCLASSIFIED in requested
                  and snapshot_info.get("family_survey") else None)
        if observations.get(UNCLASSIFIED) or retries.get(UNCLASSIFIED) or survey:
            _persist_unclassified(repo, observations.get(UNCLASSIFIED, []), batches.get(UNCLASSIFIED),
                                  retries=retries.get(UNCLASSIFIED, ()), survey=survey)
        placement = None
        if expanded and UNCLASSIFIED in requested:
            from . import genus_review
            placement = genus_review.prepare(repo, output, snapshot, threads, selected, changes)
        review_args = {}
        if resolution is not None:
            from .candidate_review import decide
            if resolution["action"] == "revise_start":
                changes.enter_context(guard_revisions(repo, selected, []))
            options = {"changes": changes} if resolution["action"] in {"release", "exclude", "correct_orf1", "recheck", "accept_review", "review_batch", "withdraw", "restore"} else {}
            review_args[selected[0]] = decide(repo, selected[0], resolution, output, threads, **options)
        elif not refresh_only:
            from .auto_start import queue_existing
            review_args = apply_pending(repo, selected, observations, output, threads, changes)
            queue_existing(repo, selected, observations, review_args, output, threads, changes)
        automatic = {}
        if resolution is None:
            from .auto_reference_recheck import recheck_references
            automatic = recheck_references(
                repo, selected, observations, output, threads, changes, review_args,
                ignored=lambda genus, bundle: _ignored(repo, genus, bundle, version if genus in requested else None),
            )
        metadata_before = repo.metadata_fingerprint(include_annotations=False)
        source_before = source_fingerprint(repo.src)
        result = dict(schema="scanellome-candidate-cycle-v1", status="ready", base_commit=plan["base_commit"], exports=[], changed_files=[])
        for genus in selected:
            destination = output / "representatives" / genus
            try:
                if genus in bootstrap_errors:
                    raise ValueError("Frozen representative review could not be verified: " + bootstrap_errors[genus])
                requested_version = version if genus in requested else None
                if resolution is not None and resolution["action"] == "recheck":
                    from .review_recheck import save_recheck
                    item = save_recheck(repo, genus, review_args[genus], destination)
                else:
                    item = _build_genus(repo, genus, destination, requested_version=requested_version, threads=threads,
                                        observations=observations.get(genus, []), samples=batches.get(genus),
                                        review_edit=review_args.get(genus), retries=retries.get(genus, ()),
                                        automatic_review=automatic.get(genus),
                                        automatic_start_update=resolution is None and genus in review_args,
                                        generation_base=generation_bases.get(genus), update=not refresh_only)
            except (ValueError, RuntimeError, OSError) as exc:
                if placement is not None and (genus in placement.values() or genus not in requested):
                    raise ValueError("Could not finalize genus review for " + genus) from exc
                if genus in automatic:
                    raise ValueError("Automatic reference recheck could not be finalized: " + str(exc)) from exc
                if genus in review_args and (resolution is None or resolution["action"] == "revise_start"):
                    raise ValueError("Start revision could not be finalized: " + str(exc)) from exc
                item = dict(genus=genus, status="failed", error=str(exc))
                result["status"] = "incomplete"
            result["exports"].append(item)
        try:
            finalize_export_metadata(repo, result["exports"], metadata_before=metadata_before, source_before=source_before)
        except (ValueError, OSError) as exc:
            if review_args or automatic or placement:
                raise
            result["status"] = "incomplete"
            result["metadata_error"] = str(exc)
        if resolution is not None:
            if result["status"] != "ready":
                raise ValueError("Candidate review could not be finalized: " + str(result["exports"]))
            from .candidate_review import verify_decision
            verify_decision(repo, selected[0], resolution)
        if placement:
            result["genus_review"] = dict(projected=placement, report=genus_review.REPORT + "/placements.tsv")
        if expanded and UNCLASSIFIED in requested and snapshot_info.get("family_survey"):
            from .screening.survey_registry import persist
            from .unclassified_curation import owned
            result["survey_registry_count"] = persist(repo.root, snapshot, owned=owned(repo.root))
        if resolution is None and result["status"] == "ready":
            from .unclassified_species import refresh
            reviews = refresh(repo.root, set(selected) | set(requested), threads)
            if reviews:
                result["species_review"] = reviews
        if UNCLASSIFIED in requested:
            from .unclassified_curation import inventory, unassigned_fasta
            from .unclassified import local_reader
            rows, _ = inventory(local_reader(repo.root), repo.revision())
            data = unassigned_fasta(rows)
            atomic_bytes(output / "Unclassified.fasta", data)
            result["unclassified"] = dict(file="Unclassified.fasta", count=data.count(b">"), sha256=sha(data))
        after = _tracked_inputs(repo)
        result["changed_files"] = sorted(path for path in set(plan["before"]) | set(after) if plan["before"].get(path) != after.get(path))
        _save(output / "changed-files.json", result["changed_files"])
        _save(output / "cycle.json", result)
        plan["status"] = "complete" if result["status"] == "ready" else "incomplete"
        if plan["status"] == "complete":
            plan["completion_sha256"] = _completion_digest(output, after, metadata_before, input)
        _save(plan_path, plan)
        return result
