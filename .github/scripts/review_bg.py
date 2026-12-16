"""Read-only TTMV and TTMDV update review for SCANellome Database 2026.1."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import shutil
import sys
import tempfile
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "src"
sys.path.insert(0, str(Path(__file__).resolve().parent / "bg_engine"))

from download_2026 import NCBI, query_for
from update2026.config import GENERA, locked, save_json, source_fingerprint
from update2026.core import (InvalidORF1, accession, digest, extract_orfs, ictv_status,
                             inventory, partition, read_fasta, read_ictv, write_fasta, write_tsv)
from update2026.align import Comparator, METHOD, amino_options, prepare_sequence
from update2026.classify import Classifier, References
from update2026.reference_check import check_references

SUPPORTED = ("gamma", "beta")
POLICY = "2026.1-bg-review.1"
ALPHA_2026 = {
    **dict.fromkeys("PI204613 PI264156 PI264520 PI264523 PW219665 PY602342 PY602345 PY602398 PY602412".split(), "patent"),
    **dict.fromkeys("PY602413 PY602414 PY602415 PY602441 PY602442 PY602443 PY602444 PY602445 PY602446".split(), "patent"),
    **dict.fromkeys("PY602449 PY602450 PY602451 PY602452 QP665254 QP885778 QP885779 QP885780 QP885782".split(), "patent"),
    **dict.fromkeys("QP885783 QP885784 QP885873 QP885874 QP885877 QP885878 QP885881 QP885882 QP885883".split(), "patent"),
    **dict.fromkeys("QP885889 QQ241544 QQ241545 QQ241546 QQ241547 QQ241548 QQ241549 QQ241550 QQ241639".split(), "patent"),
    **dict.fromkeys("QQ241640 QQ241641 QQ241642 QQ241643 QQ241644 QQ241647 QQ241648 QQ241649 QQ241652".split(), "patent"),
    **dict.fromkeys("PP255579 PP255581 PP255595 PP255596 PP255598 PP255600 PP255610 PP255617 PP255637".split(), "ambiguity"),
    **dict.fromkeys("PP255643 PP255703 PP255735 PP255760 PP255770 PP255785 PP255791 PV421322 PV421325".split(), "ambiguity"),
    **dict.fromkeys("PP255675 PP255614 PP255616 PP255644 PP255776".split(), "stop"),
    **dict.fromkeys("PZ934805 PP255702 PV857999 PV858240 PV858366 PV859075 PV859405 PV859579 PV861267".split(), "deferred"),
    **dict.fromkeys("PP255586 PP255654 PV421324 PP255777 PP255683 PP255701 PP255729 PP255734 PP255755".split(), "under_review"),
    **dict.fromkeys("AX025718 AX025830 AX174942".split(), "historical_patent"),
}
ID = re.compile(r"[A-Za-z][A-Za-z0-9_]*[0-9](?:\.[0-9]+)?")
SHEET = ["genus", "accession", "status", "reason"]
DIVISIONS = {"all": None, "patent": "gbdiv_pat", "synthetic": "gbdiv_syn"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def stamp(genus):
    return {"genera": [genus], "commit": os.getenv("GITHUB_SHA"), "run_id": os.getenv("GITHUB_RUN_ID"),
            "time_utc": datetime.now(timezone.utc).isoformat(), "policy": POLICY,
            "source_sha256": source_fingerprint(SRC)}


def log_summary(lines):
    body = "\n".join(lines) + "\n"
    if os.getenv("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as out:
            out.write(body)


def write_count(count):
    if os.getenv("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as fp:
            print(f"count={count}", file=fp)


def select_inputs(info):
    by_genus, anywhere, history, excluded = inventory(SRC)
    work, ledger = {}, []
    external = {}
    for g in info["genera"]:
        found = info["searches"][g]
        for field, div in DIVISIONS.items():
            ids = found[field]["ids"]
            query = found[field]["query"]
            term = query_for(g)
            require(query["query"] == (f"({term}) AND {div}[PROP]" if div else term) and
                    (not div or div in str(query.get("query_translation")).lower()),
                    f"Unverified query for {g} - {field}")
            require(len(ids) == query["count"] and all(ID.fullmatch(k) for k in ids) and
                    len(set(map(accession, ids))) == len(ids), f"Invalid snapshot list for {g}")
        for field in ("patent", "synthetic"):
            for key in found[field]["ids"]:
                external.setdefault(accession(key), set()).add(field)
    for g in info["genera"]:
        groups = partition(info["searches"][g]["all"]["ids"], by_genus[g], anywhere, history, excluded)
        work[g] = []
        for reason, values in groups.items():
            for item in values:
                acc = accession(item)
                labels = sorted(external.get(acc, ()))
                if reason != "new":
                    status = "excluded" if reason == "excluded" else "skipped"
                    ledger.append((g, item, status, "+".join([reason] + labels)))
                elif labels:
                    ledger.append((g, item, "excluded", "+".join(labels)))
                elif acc in ALPHA_2026:
                    rule = ALPHA_2026[acc]
                    status = "deferred" if rule in {"deferred", "under_review"} else "excluded"
                    ledger.append((g, item, status, "alpha_2026_1_" + rule))
                else:
                    work[g].append(item)
    return work, ledger


def fetch(client, ids):
    records, hosts = {}, {}
    for start in range(0, len(ids), 60):
        batch = ids[start:start + 60]
        xml = client.request("efetch.fcgi", db="nuccore", id=",".join(batch), rettype="gb", retmode="xml")
        root = ElementTree.fromstring(xml)
        require(root.tag == "GBSet", "Unexpected NCBI response")
        for rec in root.findall("GBSeq"):
            key = rec.findtext("GBSeq_accession-version")
            seq = (rec.findtext("GBSeq_sequence") or "").upper()
            division = rec.findtext("GBSeq_division")
            require(key in batch and key not in records and seq and
                    len(seq) == int(rec.findtext("GBSeq_length")) and not set(seq) - set("ACGTRYSWKMBDHVN"),
                    "Incomplete or unexpected NCBI record")
            require(division and division not in {"PAT", "SYN"}, "NCBI division changed. Repeat collection.")
            values = {q.findtext("GBQualifier_value", "").strip().lower()
                      for feature in rec.findall(".//GBFeature") if feature.findtext("GBFeature_key") == "source"
                      for q in feature.findall(".//GBQualifier") if q.findtext("GBQualifier_name") == "host"}
            hosts[key] = "Homo_sapiens" if len(values) == 1 and values <= {"homo sapiens", "human", "homo sapiens (human)"} else ""
            records[key] = seq
    require(set(records) == set(ids), "Missing or superseded accession versions. Repeat collection.")
    return records, hosts


def collect(folder, genus):
    require(not folder.exists(), "Select a new input directory")
    info = stamp(genus)
    client = NCBI(os.getenv("NCBI_EMAIL", ""))
    searches = {}
    for genus in info["genera"]:
        print(f"NCBI - {genus}", flush=True)
        term = query_for(genus)
        found = {}
        for label, div in DIVISIONS.items():
            ids, query = client.search(genus, term=f"({term}) AND {div}[PROP]" if div else term)
            found[label] = {"ids": sorted(ids), "query": query}
        searches[genus] = found
    info.update(searches=searches, files={})
    work, _ = select_inputs(info)
    folder.mkdir(parents=True)
    for g in info["genera"]:
        ids = work[g]
        print(f"{g} - hits={len(searches[g]['all']['ids'])} new={len(ids)}", flush=True)
        entries, hosts = fetch(client, ids)
        path = folder / (g + ".fasta")
        write_fasta(path, [(k, entries[k]) for k in ids])
        info["files"][g] = {"sha256": digest(path), "count": len(ids), "hosts": hosts}
        print(f"{path.name} - downloaded={len(entries)}", flush=True)
    require(source_fingerprint(SRC) == info["source_sha256"], "Source changed during collection")
    info["status"] = "complete"
    save_json(folder / "snapshot.json", info)
    count = sum(len(items) for items in work.values())
    write_count(count)


def load_snapshot(folder, genus):
    path = folder / "snapshot.json"
    names = {"snapshot.json", genus + ".fasta"}
    require(not folder.is_symlink() and {p.name for p in folder.iterdir()} == names and
            all(p.is_file() and not p.is_symlink() for p in folder.iterdir()), "Invalid input directory")
    raw = json.loads(path.read_text())
    require(raw["policy"] == POLICY and raw["status"] == "complete" and
            raw["genera"] == [genus] and set(raw["searches"]) == set(raw["files"]) == {genus}, "Incompatible snapshot")
    needed, ledger = select_inputs(raw)
    work = {}
    for g in raw["genera"]:
        path = folder / (g + ".fasta")
        entry = raw["files"][g]
        require(digest(path) == entry["sha256"], "Checksum mismatch for " + g)
        pairs = read_fasta(path)
        records = dict(pairs)
        require(len(records) == len(pairs) == entry["count"] and
                set(records) <= set(raw["searches"][g]["all"]["ids"]) and
                set(records) == set(entry["hosts"]) and set(entry["hosts"].values()) <= {"", "Homo_sapiens"},
                "Invalid input IDs or hosts for " + g)
        require(set(needed[g]) <= set(records), "Base changed. Repeat collection to retrieve missing entries.")
        work[g] = [(k, records[k]) for k in needed[g]]
    return raw, work, ledger


def quality(seq):
    reasons = []
    if 200 * sum(b not in "ACGT" for b in seq) > len(seq):
        reasons.append("ambiguity_over_0.5pct")
    try:
        translated = prepare_sequence(seq)
    except InvalidORF1 as exc:
        reasons.append("invalid_orf1: " + str(exc))
    else:
        if translated.possible_stops:
            stops = {seq[i:i + 3] for i in range(0, len(seq) - 3, 3)
                     if "*" in amino_options(seq[i:i + 3])}
            if "NNN" in stops:
                reasons.append("unresolved_NNN")
            if stops - {"NNN"}:
                reasons.append("possible_internal_stop")
    return reasons


def screen(work, scratch, ledger, threads):
    passing = []
    for g in work:
        if not work[g]:
            continue
        folder = scratch / g
        folder.mkdir()
        try:
            unique, issues = extract_orfs(work[g], SRC, folder, threads=threads)
        except InvalidORF1:
            unique, issues = [], []
            for i, row in enumerate(work[g]):
                sub = folder / str(i)
                sub.mkdir()
                try:
                    valid, invalid = extract_orfs([row], SRC, sub, threads=1)
                except InvalidORF1 as exc:
                    issues.append((accession(row[0]), "invalid_orf1: " + str(exc), 0))
                else:
                    unique.extend(valid)
                    issues.extend(invalid)
        ids = {accession(k): k for k, _ in work[g]}
        require(Counter([a for a, _ in unique] + [a for a, _, _ in issues]) == Counter(ids.keys()),
                f"Incomplete extraction ledger for {g}")
        for a, reason, count in issues:
            ledger.append((g, ids[a], "review", reason))
        for a, seq in unique:
            reasons = quality(seq)
            if reasons:
                status = "excluded" if "ambiguity_over_0.5pct" in reasons else "review"
                ledger.append((g, ids[a], status, "+".join(reasons)))
            else:
                passing.append((a, seq, g, ids[a]))
    return passing


def reference_flags(refs, raw):
    excluded = inventory(SRC)[3]
    signals = {}
    for acc in excluded:
        signals.setdefault(acc, set()).add("AC_list")
    for g in raw["genera"]:
        for label in ("patent", "synthetic"):
            for item in raw["searches"][g][label]["ids"]:
                signals.setdefault(accession(item), set()).add(label)
    for acc, rule in ALPHA_2026.items():
        signals.setdefault(acc, set()).add("alpha_2026_1_" + rule)
    flagged = {}
    buckets = list(refs.by_root.values()) + [items for groups in refs.groups.values() for items in groups.values()]
    for items in buckets:
        for _, acc, seq in items:
            reasons = set(signals.get(acc, ()))
            if set(seq) - set("ACGT"):
                reasons.update(quality(seq))
            if len(seq) < 1800 or seq[:3] not in ("ATG", "ACG"):
                reasons.add("historical_boundary_warning")
            if reasons:
                flagged.setdefault(acc, set()).update(reasons)
    return flagged


def classify_batch(passing, refs, compare, statuses, flags, raw, stage, reports, ledger):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from candidate_bg import annotation, prior

    species_meta = {g: prior(g)[2] for g in raw["genera"]}
    ictv = {species: str(status).lower() for species, status in statuses.items()}
    classifier = Classifier(refs, compare, statuses)
    accepted, routing, matches, traced = [], {}, {}, {}
    pending = sorted(passing)
    pass_id = 0
    while pending:
        pass_id += 1
        unresolved, added = [], 0
        print(f"Classification - pass={pass_id} records={len(pending)}", flush=True)
        for i, (acc, seq, g, key) in enumerate(pending, 1):
            if i > 1 and (i - 1) % 100 == 0:
                print(f"Classified {i - 1}/{len(pending)}", flush=True)
            hits, sp, decision, _, steps = classifier.decide(acc, seq, g)
            dest = refs.species_genus[sp] if sp else ""
            routing[acc] = (key, g, dest, pass_id, decision, ";".join(steps))
            matches[acc] = [(key, s, hit[1], "%.8f" % hit[0], ictv_status(s, statuses))
                            for s, hit in sorted(hits.items()) if hit[0] >= 69]
            group_refs = set()
            traced[acc] = []
            for (a, genus), group in classifier.group_cache.items():
                if a == acc:
                    for root, hit in sorted(group.items()):
                        group_refs.add(hit[1])
                        traced[acc].append((key, genus, root, hit[1], "%.8f" % hit[0]))
            if decision != "single_species":
                unresolved.append((acc, seq, g, key))
                continue
            ref = hits[sp][1]
            db = refs.species_path[sp].parent.name
            host = raw["files"][g]["hosts"][key]
            reasons = []
            if dest != g:
                reasons.append("other_genus")
            if ref in flags:
                reasons.append("reference_review=" + ref)
            if group_refs & flags.keys():
                reasons.append("group_reference_review=" + ",".join(sorted(group_refs & flags.keys())))
            if dest == g:
                _, issue = annotation(dict(genus=g, database=db, species=sp, accession=acc, host=host),
                                      species_meta[g], ictv)
                if issue:
                    reasons.append(issue)
            if reasons:
                ledger.append((g, key, "deferred", "+".join(reasons)))
            else:
                rel = Path("src") / db / sp / (acc + ".fasta")
                require((ROOT / rel.parent).resolve() == refs.species_path[sp] and
                        not os.path.lexists(ROOT / rel) and not (stage / rel).exists(),
                        "Candidate path conflict for " + acc)
                path = stage / rel
                path.parent.mkdir(parents=True, exist_ok=True)
                write_fasta(path, [(acc, seq)])
                accepted.append((acc, g, db, sp, host, ref, pass_id, "%.8f" % hits[sp][0], key))
                ledger.append((g, key, "candidate", decision))
                refs.add(sp, acc, seq)
                added += 1
            classifier.forget(acc)
        if not added:
            for a, _, genus, key in unresolved:
                ledger.append((genus, key, "review", routing[a][4]))
            break
        pending = unresolved
    write_tsv(reports / "classification.tsv", ["accession", "source_genus", "target_genus", "pass",
              "decision", "search_stages"], routing.values())
    write_tsv(reports / "matches.tsv", ["accession", "species", "reference", "identity_percent", "ictv_status"],
              [row for values in matches.values() for row in values])
    write_tsv(reports / "groups.tsv", ["accession", "genus", "database", "reference", "identity_percent"],
              [row for values in traced.values() for row in values])
    write_tsv(reports / "candidates.tsv", ["accession", "genus", "database", "species", "host",
              "reference", "pass", "identity_percent", "accession_version"], accepted)
    return {row[0] for row in accepted}


def review(folder, reports, stage, threads, genus):
    require(not stage.exists() and not reports.exists(), "Choose new report and staging directories")
    info = stamp(genus)
    raw, work, ledger = load_snapshot(folder, genus)
    reports.mkdir(parents=True)
    (stage / "src").mkdir(parents=True)
    refs = References(SRC)
    statuses = read_ictv(SRC)
    write_tsv(reports / "ictv_unknown.tsv", ["species", "database"],
              [(s, path.parent.name) for s, path in sorted(refs.species_path.items())
               if ictv_status(s, statuses) == "unknown"])
    ref_check = check_references(refs, reports, skip_invalid=True)
    flags = reference_flags(refs, raw)
    write_tsv(reports / "reference_flags.tsv", ["accession", "reasons"],
              [(a, "+".join(sorted(v))) for a, v in sorted(flags.items())])
    with tempfile.TemporaryDirectory(prefix="scanellome-") as d:
        passing = screen(work, Path(d), ledger, threads)
        compare = Comparator(threads=threads)
        try:
            accepted = classify_batch(passing, refs, compare, statuses, flags, raw, stage, reports, ledger)
        finally:
            compare.close()
    expected = Counter((g, k) for g in raw["genera"] for k in raw["searches"][g]["all"]["ids"])
    require(Counter((g, k) for g, k, _, _ in ledger) == expected, "Review ledger mismatch")
    require(Counter(accession(k) for _, k, s, _ in ledger if s == "candidate") == Counter(accepted),
            "Candidate ledger mismatch")
    require({p.stem for p in stage.rglob("*.fasta")} == accepted, "Staging mismatch")
    write_tsv(stage / "accessions_added.tsv", ["accession"], [(a,) for a in sorted(accepted)])
    require(source_fingerprint(SRC) == info["source_sha256"], "Working tree changed")
    write_tsv(reports / "decisions.tsv", SHEET, sorted(ledger))
    for name in ("review", "deferred", "excluded"):
        write_tsv(reports / (name + ".tsv"), SHEET, sorted(row for row in ledger if row[2] == name))
    labels = ["skipped", "excluded", "review", "deferred", "candidate"]
    summary = []
    for g in raw["genera"]:
        counts = Counter(s for genus, _, s, _ in ledger if genus == g)
        summary.append((g, sum(counts.values()), *(counts[k] for k in labels)))
    columns = ["genus", "hits"] + labels
    write_tsv(reports / "summary.tsv", columns, summary)
    info.update(status="reviewed", input_run=raw["run_id"], input_commit=raw["commit"],
                input_sha256=digest(folder / "snapshot.json"), reference_check=ref_check,
                collection_time=raw["time_utc"], method=METHOD, comparisons=compare.calls,
                candidates=len(accepted), preclassification=True, recombination_screen=False)
    save_json(reports / "review.json", info)
    for name in ("candidates.tsv", "summary.tsv", "review.json"):
        shutil.copyfile(reports / name, stage / name)
    files = {p.relative_to(stage).as_posix(): digest(p) for p in sorted(stage.rglob("*")) if p.is_file()}
    save_json(stage / "manifest.json", {**info, "files": files})
    write_count(len(accepted))
    for genus, hits, skipped, excluded, held, deferred, keep in summary:
        print(f"{genus} - candidates={keep} review={held} deferred={deferred} "
              f"excluded={excluded} skipped={skipped}", flush=True)
    log_summary(["### Classification", "", "| " + " | ".join(columns) + " |",
                 "|" + " --- |" * len(columns)] +
                ["| " + " | ".join(map(str, row)) + " |" for row in summary] +
                ["", "Details - `decisions.tsv`"])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["collect", "review"])
    p.add_argument("--genus", choices=SUPPORTED, required=True)
    p.add_argument("--input-dir", type=Path, required=True)
    p.add_argument("--out", type=Path)
    p.add_argument("--staging", type=Path)
    p.add_argument("--threads", type=int, default=4)
    args = p.parse_args()
    if args.mode == "review" and (not args.out or not args.staging or args.threads < 1):
        p.error("review requires --out, --staging and a positive thread count")
    for path in (args.input_dir, args.out, args.staging):
        if path:
            require(ROOT not in path.resolve().parents and ROOT != path.resolve(), "Output must be outside the repository")
    with locked(SRC, shared=True):
        if args.mode == "collect":
            collect(args.input_dir, GENERA[args.genus])
        else:
            review(args.input_dir, args.out, args.staging, args.threads, GENERA[args.genus])


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError, ElementTree.ParseError) as error:
        sys.exit(str(error))
