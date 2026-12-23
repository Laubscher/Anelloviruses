"""Search and download records without extracting ORFs or updating the database."""

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import csv
import json
import os
import re
from xml.etree import ElementTree
from .config import UNCLASSIFIED, select_genera, locked, source_fingerprint, save_json
from .core import (
    accession,
    digest,
    inventory,
    partition,
    read_fasta,
    write_fasta,
    write_tsv,
)
from .genbank_orf1 import COLUMNS, DECISIONS, screen_annotation
from .metadata import fields
from .mirror_catalog import isolation_reason, require_publishable
from .genus_queue import PARTIAL, selected_routes, supplement
from .ncbi import NCBI, query_for
from .policy import CurationPolicy, POLICY
from .sample_metadata import parse_sample, validate_samples

DIVISIONS = {"all": None, "patent": "gbdiv_pat", "synthetic": "gbdiv_syn"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stamp(repo, genera):
    return {
        "schema": "scanellome-input-v1",
        "genera": list(genera),
        "commit": repo.revision(),
        "run_id": os.getenv("GITHUB_RUN_ID"),
        "time_utc": datetime.now(timezone.utc).isoformat(),
        "policy": POLICY,
        "source_sha256": source_fingerprint(repo.src),
        "metadata_sha256": repo.metadata_fingerprint(),
    }


def select_inputs(repo, info, policy):
    by_genus, anywhere, history, excluded = inventory(repo.src)
    order = info["genera"]
    if info.get("family_survey"):
        from .screening.survey import archived_accessions
        history.update(archived_accessions(repo))
        order = sorted(order, key=lambda genus: genus == UNCLASSIFIED)
    work, ledger = {}, []
    seen = set()
    routes = selected_routes(info, policy.genus_queue)
    require(info.get("genus_queue", {}) == routes, "The genus queue changed. Repeat collection.")
    retries = selected_routes(info, policy.retry_no_hit)
    require(info.get("retry_no_hit", {}) == retries, "The no_hit queue changed. Repeat collection.")
    queued = {**policy.genus_queue, **policy.retry_no_hit}
    flagged = {}
    if routes or retries:
        for search in info["searches"].values():
            for label in ("patent", "synthetic"):
                for item in search[label]["ids"]:
                    flagged.setdefault(accession(item), set()).add(label)
    for genus in order:
        found = info["searches"][genus]
        ids = found["all"]["ids"]
        require(
            len(set(map(accession, ids))) == len(ids),
            "Multiple versions of the same accession in the input",
        )
        external = {}
        for label in ("patent", "synthetic"):
            for key in found[label]["ids"]:
                external.setdefault(accession(key), set()).add(label)
        groups = partition(ids, by_genus.get(genus, set()), anywhere, history, excluded)
        work[genus] = []
        for reason, values in groups.items():
            for key in values:
                acc = accession(key)
                if acc in queued and info.get("source") == "ncbi":
                    if queued[acc] != genus:
                        ledger.append((genus, key, "skipped", "queued_for_" + queued[acc]))
                    elif acc in flagged:
                        ledger.append((genus, key, "excluded", "+".join(sorted(flagged[acc]))))
                    else:
                        require(acc not in anywhere and acc not in seen, "Queued accession already present")
                        seen.add(acc)
                        work[genus].append(key)
                elif repo.history.name == "accessions.tsv" and acc in policy.rules:
                    ledger.append((genus, key, *policy.rules[acc]))
                elif reason != "new":
                    ledger.append(
                        (
                            genus,
                            key,
                            "excluded" if reason == "excluded" else "skipped",
                            reason,
                        )
                    )
                elif acc in external:
                    ledger.append(
                        (genus, key, "excluded", "+".join(sorted(external[acc])))
                    )
                elif acc in policy.rules:
                    ledger.append((genus, key, *policy.rules[acc]))
                elif acc in seen:
                    ledger.append((genus, key, "skipped", "duplicate_input_genus"))
                else:
                    work[genus].append(key)
                    seen.add(acc)
    return work, ledger


def fetch(client, ids, *, annotations=None, samples=None, taxonomy=None, external=None):
    records, hosts = {}, {}
    for start in range(0, len(ids), 60):
        batch = ids[start : start + 60]
        xml = client.request(
            "efetch.fcgi", db="nuccore", id=",".join(batch), rettype="gb", retmode="xml"
        )
        root = ElementTree.fromstring(xml)
        require(root.tag == "GBSet" and all(rec.tag == "GBSeq" for rec in root), "Unexpected NCBI response")
        for rec in root.findall("GBSeq"):
            key = rec.findtext("GBSeq_accession-version")
            seq = (rec.findtext("GBSeq_sequence") or "").upper()
            division = rec.findtext("GBSeq_division")
            require(
                key in batch
                and key not in records
                and ((seq and len(seq) == int(rec.findtext("GBSeq_length")))
                     or (not seq and taxonomy is not None and rec.findtext("GBSeq_contig", "").strip()))
                and not set(seq) - set("ACGTRYSWKMBDHVN"),
                "Incomplete or unexpected NCBI record",
            )
            require(
                division and division not in {"PAT", "SYN"},
                "NCBI division changed. Repeat collection.",
            )
            if taxonomy is not None:
                from .screening.discovery import _genus, _host
                taxonomy[key] = (_host(rec), _genus(rec))
                if external is not None:
                    external.observe(key, rec, taxonomy[key][1])
            else:
                require_publishable([key])
                if "Anelloviridae" in rec.findtext("GBSeq_taxonomy", ""):
                    from .screening.discovery import _genus
                    require(not isolation_reason(key, _genus(rec), UNCLASSIFIED),
                            "External taxon requires a family survey: " + key)
            values = {
                q.findtext("GBQualifier_value", "").strip().lower()
                for feature in rec.findall(".//GBFeature")
                if feature.findtext("GBFeature_key") == "source"
                for q in feature.findall(".//GBQualifier")
                if q.findtext("GBQualifier_name") == "host"
            }
            if len(values) == 1 and values <= {
                "homo sapiens",
                "human",
                "homo sapiens (human)",
            }:
                hosts[key] = "Homo_sapiens"
            elif len(values) == 1 and re.fullmatch(
                r"[a-z]+ [a-z]+", next(iter(values))
            ):
                hosts[key] = next(iter(values)).capitalize().replace(" ", "_")
            else:
                hosts[key] = ""
            records[key] = seq
            if samples is not None:
                samples[key] = parse_sample(rec)
            if annotations is not None:
                annotations[key] = screen_annotation(rec)
    require(
        set(records) == set(ids),
        "Missing or superseded accession versions. Repeat collection.",
    )
    return records, hosts


def collect(repo, genera, output, *, email="", client=None, check_only=False, family_survey=False):
    """Save search results and downloaded records with their checksums."""
    selected = select_genera(genera)
    require(bool(selected), "Select at least one genus")
    output = repo.output(output)
    client = client or NCBI(email)
    policy = CurationPolicy.load(repo.curation)
    with locked(repo.src, shared=True):
        info = stamp(repo, selected)
        searches = {}
        if family_survey:
            info["family_survey"] = True
        for genus in selected:
            print("Searching NCBI for " + genus, flush=True)
            term = query_for(genus, family_survey=True) if family_survey else query_for(genus)
            found = {}
            for label, div in DIVISIONS.items():
                query = f"({term}) AND {div}[PROP]" if div else term
                ids, details = client.search(genus, term=query)
                require(len(ids) == details["count"], "Incomplete NCBI search results")
                if div:
                    require(
                        div in str(details.get("query_translation")).lower(),
                        "Could not verify the NCBI division",
                    )
                found[label] = {"ids": sorted(ids), "query": details}
            if family_survey and genus == UNCLASSIFIED and not check_only:
                # This is an ID-only search. Fetch each record once in the normal batches.
                ids, details = client.search(genus, term=query_for(genus))
                require(len(ids) == details["count"], "Incomplete legacy host search")
                found["legacy"] = {"ids": sorted(ids), "query": details}
            supplement(client, genus, found, {**policy.genus_queue, **policy.retry_no_hit}, DIVISIONS)
            searches[genus] = found
        info.update(searches=searches, files={}, source="ncbi", orf1=False)
        info["genus_queue"] = selected_routes(info, policy.genus_queue)
        info["retry_no_hit"] = selected_routes(info, policy.retry_no_hit)
        needed, ledger = select_inputs(repo, info, policy)
        output.mkdir(parents=True)
        annotation_rows = []
        audit = None
        if family_survey:
            from .screening.inventory_audit import write_history
            write_history(repo, output, info)
        if family_survey and not check_only:
            from .screening.family import FamilyAudit
            audit = FamilyAudit(client, info, repo.root, needed)
        if not check_only:
            info["schema"] = "scanellome-input-v2"
        info["status"] = "running"
        save_json(output / "snapshot.json", info)
        for genus in selected:
            ids = needed[genus]
            print(
                f"{genus} - hits={len(searches[genus]['all']['ids'])} to_process={len(ids)}",
                flush=True,
            )
            if not check_only:
                annotations, samples = {}, {}
                if audit:
                    taxonomy = {}
                    records, hosts = fetch(client, ids, annotations=annotations, samples=samples,
                                           taxonomy=taxonomy, external=audit.external)
                    minima = audit.select(genus, ids, taxonomy, records, hosts, ledger)
                    ids = [key for key in ids if accession(key) in minima]
                    samples = {key: samples[key] for key in ids}
                else:
                    records, hosts = fetch(client, ids, annotations=annotations, samples=samples)
                active, held = [], []
                for key in ids:
                    status, reason, locations = annotations[key]
                    annotation_rows.append((genus, key, status, reason, locations))
                    if status == "eligible":
                        active.append((key, records[key]))
                    else:
                        held.append((key, records[key]))
                        ledger.append((genus, key, status, reason))
                path = output / (genus + ".fasta")
                write_fasta(path, active)
                entry = {
                    "sha256": digest(path),
                    "count": len(active),
                    "hosts": {key: hosts[key] for key, _ in active},
                    "samples": validate_samples(samples),
                    "quarantine_count": len(held),
                    "partial_hosts": {k: hosts[k] for k, _ in held if annotations[k][1] in PARTIAL},
                }
                if audit:
                    entry["minimum_by_accession"] = minima
                if held:
                    quarantine = output / (genus + ".quarantine.fasta")
                    write_fasta(quarantine, held)
                    entry["quarantine_sha256"] = digest(quarantine)
                    print(f"{genus} - ORF1 annotations: {len(held)} held, {len(active)} eligible")
                info["files"][genus] = entry
        if audit:
            audit.save(output, info)
        if not check_only:
            report = output / "genbank_orf1.tsv"
            write_tsv(report, COLUMNS, annotation_rows)
            info["genbank_orf1_sha256"] = digest(report)
        require(
            source_fingerprint(repo.src) == info["source_sha256"]
            and repo.metadata_fingerprint() == info["metadata_sha256"],
            "The database changed during collection",
        )
        info["status"] = "checked" if check_only else "complete"
        write_tsv(
            output / "selection.tsv", ["genus", "accession", "status", "reason"], ledger
        )
        save_json(output / "snapshot.json", info)
    return info


def import_fasta(repo, genus, fasta, output, *, orf1=False, host=""):
    """Save a local FASTA snapshot for reuse, including previously extracted ORFs."""
    selected = select_genera([genus])
    require(len(selected) == 1, "Specify one genus per local FASTA file")
    genus = selected[0]
    output = repo.output(output)
    rows = read_fasta(fasta)
    ids = [accession(h) for h, _ in rows]
    require_publishable(ids)
    for header, _ in rows:
        reported = fields(header, strict=False).get("GENUS", "")
        if reported != UNCLASSIFIED:
            require(not isolation_reason(header, reported, genus), "External or conflicting FASTA genus")
    require(len(ids) == len(set(ids)), "Duplicate accessions in the local FASTA file")
    with locked(repo.src, shared=True):
        info = stamp(repo, selected)
        output.mkdir(parents=True)
        path = output / (genus + ".fasta")
        write_fasta(path, [(accession(h), s) for h, s in rows])
        hosts = {
            accession(h): fields(h, strict=False).get("HOST", host) for h, _ in rows
        }
        info.update(
            status="complete",
            source="local",
            orf1=bool(orf1),
            original_sha256=digest(Path(fasta)),
            searches={
                genus: {key: {"ids": ids if key == "all" else []} for key in DIVISIONS}
            },
            files={genus: {"sha256": digest(path), "count": len(ids), "hosts": hosts}},
        )
        save_json(output / "snapshot.json", info)
    return info


def _annotations(folder, raw):
    report = folder / "genbank_orf1.tsv"
    require(
        raw.get("source") == "ncbi" and not report.is_symlink() and report.is_file()
        and digest(report) == raw.get("genbank_orf1_sha256"),
        "Missing or changed GenBank ORF1 annotations",
    )
    results = {genus: {} for genus in raw["genera"]}
    with report.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        require(tuple(next(rows, [])) == COLUMNS, "Invalid ORF1 report header")
        for genus, key, status, reason, _ in rows:
            require(
                genus in results and key not in results[genus]
                and DECISIONS.get(reason) == status,
                "Invalid or duplicate ORF1 decision",
            )
            results[genus][key] = (status, reason)
    return results


def _check_quarantine(folder, genus, entry, records, annotations):
    held = {key for key, (status, _) in annotations.items() if status != "eligible"}
    require(
        len(held) == entry.get("quarantine_count")
        and set(records) == annotations.keys() - held,
        "ORF1 decisions do not match the downloaded records",
    )
    path = folder / (genus + ".quarantine.fasta")
    if held:
        require(
            not path.is_symlink() and path.is_file()
            and digest(path) == entry.get("quarantine_sha256"),
            "Missing or changed quarantine for " + genus,
        )
        rows = read_fasta(path)
        require(len(rows) == len(held) and {k for k, _ in rows} == held,
                "Incomplete quarantine for " + genus)
    return held


def load_snapshot(repo, folder, policy, *, reassess_partial=False, screened_only=False):
    folder = Path(folder).resolve()
    raw = json.loads((folder / "snapshot.json").read_text())
    require(
        raw.get("schema") in {"scanellome-input-v1", "scanellome-input-v2"}
        and raw.get("status") == "complete",
        "Missing, incompatible or incomplete snapshot",
    )
    require(
        raw["genera"] == select_genera(raw["genera"])
        and set(raw["genera"]) == set(raw["files"]) == set(raw["searches"]),
        "The genus lists do not match",
    )
    raw.pop("reassessed", None)
    needed, ledger = select_inputs(repo, raw, policy)
    screened = raw["schema"] == "scanellome-input-v2"
    require(not raw.get("retry_no_hit") or (screened and raw.get("orf1") is False),
            "A no_hit retry requires a screened NCBI download")
    from .metadata import SPECIES_METADATA
    if any(policy.rules.get(acc) == ("deferred", SPECIES_METADATA) for acc in raw.get("genus_queue", {})):
        require(screened and raw.get("orf1") is False, "A metadata retry requires a screened NCBI download")
    annotations = _annotations(folder, raw) if screened else {}
    pending = {}
    if raw.get("family_survey"):
        require(screened, "Expected a screened family survey")
        from .screening.family import checked_pending
        from .screening.inventory_audit import check_history
        check_history(repo, folder, raw)
        pending = checked_pending(folder, raw, annotations, repo.root)
        # The snapshot authenticates the original queues. Do not close a retry
        # that has been diverted to the taxonomy audit.
        diverted = {accession(k) for group in pending.values() for k in group}
        for field in ("genus_queue", "retry_no_hit"):
            raw[field] = {k: g for k, g in raw[field].items() if k not in diverted}
    elif any(key in raw for key in ("family_survey_sha256", "history_only_sha256", "history_only_counts", "mirror",
                                    "external_genera")) or any(
            "minimum_by_accession" in entry for entry in raw["files"].values()):
        raise ValueError("Missing family survey flag")
    work = {}
    from .screening import source_inventory
    index = None
    if screened_only and (folder / source_inventory.MANIFEST).is_file():
        index = source_inventory.load(folder, raw)
    for genus in raw["genera"]:
        path = folder / (genus + ".fasta")
        entry = raw["files"][genus]
        if index is not None:
            # The signed screening checkpoint already verified the downloads.
            # Only IDs are consumed by _screened_inputs. Never synthesize bases.
            records = dict.fromkeys(index[path.name])
            pairs = list(records.items())
            held = set(index.get(genus + ".quarantine.fasta", {}))
            expected = {k for k, (status, _) in annotations[genus].items() if status != "eligible"}
            require(held == expected and len(held) == entry["quarantine_count"]
                    and set(records) == annotations[genus].keys() - held, "Changed screened inventory")
        else:
            require(
                not path.is_symlink() and digest(path) == entry["sha256"],
                "FASTA file changed for " + genus,
            )
            pairs = read_fasta(path)
            records = dict(pairs)
            held = set()
            if screened:
                held = _check_quarantine(folder, genus, entry, records, annotations[genus])
        require_publishable(set(records) | held)
        if "samples" in entry:
            require(set(validate_samples(entry["samples"])) == set(records) | held,
                    "Sample metadata does not match the downloaded records")
        require(
            len(records) == len(pairs) == entry["count"]
            and set(records) == set(entry["hosts"])
            and set(needed[genus]) <= (set(records) | held | set(pending.get(genus, {}))),
            "Incomplete snapshot. Repeat collection.",
        )
        work[genus] = []
        partial = {k for k in held if annotations[genus][k][1] in PARTIAL}
        if reassess_partial and partial:
            hosts = entry.get("partial_hosts", {})
            require(not hosts or set(hosts) == partial, "Inconsistent partial ORF1 host metadata")
            quarantine = (dict.fromkeys(held) if index is not None else
                          dict(read_fasta(folder / (genus + ".quarantine.fasta"))))
            entry["hosts"].update({k: hosts.get(k, "") for k in partial})
        for key in needed[genus]:
            if key in pending.get(genus, {}):
                ledger.append((genus, key, "skipped", pending[genus][key]))
            elif reassess_partial and key in partial:
                raw.setdefault("reassessed", {})[key] = annotations[genus][key][1]
                work[genus].append((key, quarantine[key]))
            elif key in held:
                ledger.append((genus, key, *annotations[genus][key]))
            else:
                work[genus].append((key, records[key]))
    return raw, work, ledger
