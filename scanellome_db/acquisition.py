"""Search and download records without extracting ORFs or updating the database."""

from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
import json
import os
import re
from xml.etree import ElementTree
from .config import select_genera, locked, source_fingerprint, save_json
from .core import (
    accession,
    digest,
    inventory,
    partition,
    read_fasta,
    write_fasta,
    write_tsv,
)
from .metadata import fields
from .ncbi import NCBI, query_for
from .policy import CurationPolicy, POLICY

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
    work, ledger = {}, []
    seen = set()
    for genus in info["genera"]:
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
                if repo.history.name == "accessions.tsv" and acc in policy.rules:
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


def fetch(client, ids):
    records, hosts = {}, {}
    for start in range(0, len(ids), 60):
        batch = ids[start : start + 60]
        xml = client.request(
            "efetch.fcgi", db="nuccore", id=",".join(batch), rettype="gb", retmode="xml"
        )
        root = ElementTree.fromstring(xml)
        require(root.tag == "GBSet", "Unexpected NCBI response")
        for rec in root.findall("GBSeq"):
            key = rec.findtext("GBSeq_accession-version")
            seq = (rec.findtext("GBSeq_sequence") or "").upper()
            division = rec.findtext("GBSeq_division")
            require(
                key in batch
                and key not in records
                and seq
                and len(seq) == int(rec.findtext("GBSeq_length"))
                and not set(seq) - set("ACGTRYSWKMBDHVN"),
                "Incomplete or unexpected NCBI record",
            )
            require(
                division and division not in {"PAT", "SYN"},
                "NCBI division changed. Repeat collection.",
            )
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
    require(
        set(records) == set(ids),
        "Missing or superseded accession versions. Repeat collection.",
    )
    return records, hosts


def collect(repo, genera, output, *, email="", client=None, check_only=False):
    """Save search results and downloaded records with their checksums."""
    selected = select_genera(genera)
    require(bool(selected), "Select at least one genus")
    output = repo.output(output)
    client = client or NCBI(email)
    policy = CurationPolicy.load(repo.curation)
    with locked(repo.src, shared=True):
        info = stamp(repo, selected)
        searches = {}
        for genus in selected:
            print("Searching NCBI for " + genus, flush=True)
            term, found = query_for(genus), {}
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
            searches[genus] = found
        info.update(searches=searches, files={}, source="ncbi", orf1=False)
        needed, ledger = select_inputs(repo, info, policy)
        output.mkdir(parents=True)
        info["status"] = "running"
        save_json(output / "snapshot.json", info)
        for genus in selected:
            ids = needed[genus]
            print(
                f"{genus} - hits={len(searches[genus]['all']['ids'])} to_process={len(ids)}",
                flush=True,
            )
            if not check_only:
                records, hosts = fetch(client, ids)
                path = output / (genus + ".fasta")
                write_fasta(path, [(key, records[key]) for key in ids])
                info["files"][genus] = {
                    "sha256": digest(path),
                    "count": len(ids),
                    "hosts": hosts,
                }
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


def load_snapshot(repo, folder, policy):
    folder = Path(folder).resolve()
    raw = json.loads((folder / "snapshot.json").read_text())
    require(
        raw.get("schema") == "scanellome-input-v1" and raw.get("status") == "complete",
        "Missing, incompatible or incomplete snapshot",
    )
    require(
        raw["genera"] == select_genera(raw["genera"])
        and set(raw["genera"]) == set(raw["files"]) == set(raw["searches"]),
        "The genus lists do not match",
    )
    needed, ledger = select_inputs(repo, raw, policy)
    work = {}
    for genus in raw["genera"]:
        path = folder / (genus + ".fasta")
        entry = raw["files"][genus]
        require(
            not path.is_symlink() and digest(path) == entry["sha256"],
            "FASTA file changed for " + genus,
        )
        pairs = read_fasta(path)
        records = dict(pairs)
        require(
            len(records) == len(pairs) == entry["count"]
            and set(records) == set(entry["hosts"])
            and set(needed[genus]) <= set(records),
            "Incomplete snapshot. Repeat collection.",
        )
        work[genus] = [(key, records[key]) for key in needed[genus]]
    return raw, work, ledger
