"""Prepare a SCANellome release candidate for one genus."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
GENERA = ("Betatorquevirus", "Gammatorquevirus")
FIELDS = ("GENUS", "GROUP", "SPECIES", "GENOTYPE", "HOST", "ICTV")
ACCESSION = re.compile(r"[A-Za-z][A-Za-z0-9_]*[0-9](?:\.\d+)?")
OLD = "2025.3"


def check(test, message):
    if not test:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def hashes(root, skip=None):
    result = {}
    for p in sorted(root.rglob("*")):
        check(not p.is_symlink(), f"Unexpected symlink at {p}")
        if p.is_file() and p != skip:
            result[p.relative_to(root).as_posix()] = digest(p)
    return result


def fasta(path):
    check(path.is_file() and not path.is_symlink(), f"Missing or invalid FASTA {path}")
    text = path.read_text(encoding="utf-8-sig").strip()
    check(text.startswith(">"), f"Malformed FASTA {path}")
    seen = set()
    records = []
    for block in text[1:].split("\n>"):
        header, *lines = block.splitlines()
        key = header.partition(",")[0]
        acc = key.partition(".")[0]
        seq = "".join(lines).upper()
        check(ACCESSION.fullmatch(key) and acc not in seen and re.fullmatch("[ACGTRYSWKMBDHVN]+", seq),
              f"Invalid record in {path.name} - {acc}")
        seen.add(acc)
        records.append((acc, header, seq))
    return records


def write_fasta(path, records):
    path.write_text("".join(f">{header}\n{seq}\n" for _, header, seq in records), encoding="ascii")


def prior(genus):
    path = ROOT / "FASTA" / f"{genus}_{OLD}.fasta"
    old, metadata = fasta(path), defaultdict(set)
    for _, header, _ in old:
        fields = [part.partition("=") for part in header.split(",")[1:]]
        check(tuple(f[0] for f in fields) == FIELDS and all(f[2] for f in fields),
              f"Malformed representative header {header}")
        g, group, species, genotype, _, status = (f[2] for f in fields)
        check(g == genus and status in ("True", "False"), f"Invalid representative {header}")
        metadata[species].add((group, genotype, status))
    return path, old, metadata


def read_stage(folder):
    manifest = folder / "manifest.json"
    check(folder.is_dir() and manifest.is_file() and not manifest.is_symlink(), "Missing staging manifest")
    info = json.loads(manifest.read_text())
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    check(info["commit"] == head == os.getenv("GITHUB_SHA", head), "The staged commit differs from HEAD")
    check(info["files"] == hashes(folder, manifest), "Staging checksum mismatch")
    genera = info.get("genera")
    check(isinstance(genera, list) and len(genera) == 1 and genera[0] in GENERA, "Invalid staging genera")
    rows = {}
    expected = set()
    with (folder / "candidates.tsv").open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        check(set("accession genus database species host".split()) <= set(reader.fieldnames or ()),
              "Missing staging columns")
        for row in reader:
            g, db, species, acc = (row[k] for k in ("genus", "database", "species", "accession"))
            check(g in genera and re.fullmatch("db_" + g + r"-[A-Z0-9]+", db)
                  and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9%&_-]*", species)
                  and ACCESSION.fullmatch(acc) and "." not in acc and acc not in rows, "Invalid candidate path")
            path = Path("src") / db / species / f"{acc}.fasta"
            check((ROOT / path.parent).is_dir() and not any((ROOT / p).is_symlink() for p in path.parents)
                  and not os.path.lexists(ROOT / path), f"Unexpected destination for {acc}")
            data = fasta(folder / path)
            check(len(data) == 1 and data[0][0] == acc and data[0][1] == acc, f"Wrong staged record for {acc}")
            expected.add(path.as_posix())
            rows[acc] = {**row, "path": path, "seq": data[0][2]}
    check({p for p in info["files"] if p.startswith("src/")} == expected, "Unexpected staged src files")
    delta = (folder / "accessions_added.tsv").read_text(encoding="utf-8-sig").splitlines()
    check(delta == ["accession", *sorted(rows)], "Staging accession delta differs from candidates")
    return info, rows


def make_aligner():
    import io
    from Bio import Align
    from Bio.Align import substitution_matrices

    matrix = '''\
  A T G C S W R Y K M B V H D N
A 1 -2 -2 -2 -2 -1 -1 -2 -2 -1 -2 -1 -1 -1 -1
T -2 1 -2 -2 -2 -1 -2 -1 -1 -2 -1 -2 -1 -1 -1
G -2 -2 1 -2 -1 -2 -1 -2 -1 -2 -1 -1 -2 -1 -1
C -2 -2 -2 1 -1 -2 -2 -1 -2 -1 -1 -1 -1 -2 -1
S -2 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1
W -1 -1 -2 -2 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
R -1 -2 -1 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1
Y -2 -1 -2 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1
K -2 -1 -1 -2 -1 -1 -1 -1 -1 -2 -1 -1 -1 -1 -1
M -1 -2 -2 -1 -1 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1
B -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
V -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
H -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
D -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
N -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1 -1
'''
    aligner = Align.PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.read(io.StringIO(matrix))
    aligner.open_gap_score = -2.5
    aligner.extend_gap_score = -2.5
    aligner.mode = 'global'
    return aligner


def identity(alignment):
    points = list(zip(*alignment.coordinates)) if hasattr(alignment, "coordinates") else alignment.path
    matches = columns = 0
    for (a, b), (c, d) in zip(points, points[1:]):
        x, y = int(c - a), int(d - b)
        check(x >= 0 and y >= 0 and (not x or not y or x == y), "Invalid alignment")
        columns += max(x, y)
        if x and y:
            matches += sum(i == j for i, j in zip(alignment.target[a:c], alignment.query[b:d]))
    check(columns, "Empty alignment")
    return matches / columns


def cluster(records, threshold, work, tool, threads):
    if not records:
        return []
    src, dst = work / "input.fa", work / "output.fa"
    write_fasta(src, records)
    dst.unlink(missing_ok=True)
    subprocess.run([tool, "-c", str(threshold), "-d", "0", "-i", str(src), "-o", str(dst),
                    "-T", str(threads)], stdout=subprocess.DEVNULL, check=True)
    index = {r[0]: r for r in records}
    selected = fasta(dst)
    check(len(index) == len(records) and all(index.get(r[0]) == r for r in selected),
          "Representative records changed during clustering")
    return selected


def annotation(row, metadata, ictv):
    g, folder = row["genus"], row["species"]
    species = folder.replace(g + "-", g + "_", 1).replace("%", "/").replace("&", "/")
    options = metadata.get(species, set())
    if len(options) != 1:
        return "", "missing_or_conflicting_species_metadata"
    group, genotype, flag = next(iter(options))
    label = row["database"].partition("-")[2]
    if group != ("n/a" if label == "NA" else label) or genotype != "n/a":
        return "", "group_or_genotype_conflict"
    if str(ictv.get(folder.replace("&", "%"), flag)).lower() != flag.lower():
        return "", "ictv_conflict"
    host = "_".join(row["host"].strip().split())
    if host != "Homo_sapiens":
        return "", "host_unverified"
    fields = (g, group, species, genotype, host, flag)
    return row["accession"] + "".join(f",{k}={v}" for k, v in zip(FIELDS, fields)), ""


def representatives(genus, prior_info, additions, output, version, work, tool, threads, decisions, changes):
    previous, old, _ = prior_info
    dest = output / "FASTA" / f"{genus}_{version}.fasta"
    old_ids = {r[0] for r in old}
    uncovered = []
    if additions:
        aligner = make_aligner()
        refs = defaultdict(list)
        for ref in old:
            refs[ref[1].split(",")[3]].append(ref)
        for rec in additions:
            key, header, seq = rec
            sp = header.split(",")[3]
            score, best = max(((identity(aligner.align(ref[2], seq)[0]), ref[0]) for ref in refs[sp]),
                              key=lambda item: item[0])
            decisions.append((genus, key, sp.partition("=")[2], best, f"{score*100:.8f}", score >= 0.91))
            if score < 0.91:
                uncovered.append(rec)
    selected = cluster(uncovered, 0.91, work, tool, threads)
    if selected:
        final = cluster(selected + old, 0.92, work, tool, threads)
    else:
        final = old
    final_ids = {r[0] for r in final}
    check({r[1].split(",")[3] for r in final} == {r[1].split(",")[3] for r in old},
          f"{genus} would lose species coverage. Inspect the staged files.")
    if final_ids == old_ids:
        shutil.copyfile(previous, dest)
    else:
        write_fasta(dest, final)
    check({r[0]: r for r in fasta(dest)} == {r[0]: r for r in final}, "Representative export mismatch")
    for acc in sorted(final_ids - old_ids):
        changes.append((genus, acc, "added"))
    for acc in sorted(old_ids - final_ids):
        changes.append((genus, acc, "removed"))
    return (genus, len(additions), len(old), len(uncovered), len(selected), len(final),
            len(final_ids - old_ids), len(old_ids - final_ids))


def assemble(staging, version, output, work, tool, threads):
    import Bio

    info, entries = read_stage(staging)
    genus, = info["genera"]
    output = output / genus
    label = {"Betatorquevirus": "TTMV", "Gammatorquevirus": "TTMDV"}[genus]
    history_path = ROOT / "src/acc.csv"
    history = {s.strip().partition(".")[0] for s in history_path.read_text(encoding="utf-8-sig").splitlines()}
    check(not entries.keys() & history, "Staged accession already present in acc.csv")
    ictv = {}
    lookup = ROOT / "src/lookUpTable/ICTV.csv"
    with lookup.open(encoding="utf-8-sig", newline="") as f:
        for fields in csv.reader(f):
            if not fields or fields[0].lstrip().startswith("#"):
                continue
            check(len(fields) == 2, "Invalid ICTV table")
            name, value = (x.strip() for x in fields)
            check(value.lower() in {"true", "false"} and
                  ictv.setdefault(name, value.lower()) == value.lower(), "Conflicting ICTV entries")

    previous = prior(genus)
    check(not {r[0] for r in previous[1]} & entries.keys(), "Historical representative staged as a candidate")
    held, headers = {}, {}
    for acc, row in entries.items():
        headers[acc], reason = annotation(row, previous[2], ictv)
        if reason:
            held[acc] = reason
    while True:
        dependent = {k: "deferred_reference" for k, row in entries.items()
                     if k not in held and row.get("reference") in held}
        if not dependent:
            break
        held.update(dependent)

    (output / "src").mkdir(parents=True)
    (output / "FASTA").mkdir()
    selected = sorted(entries.keys() - held.keys())
    accepted, additions = [], []
    for acc in selected:
        row = entries[acc]
        rel = row["path"]
        dest = output / rel
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(staging / rel, dest)
        check(digest(dest) == info["files"][rel.as_posix()], "Staged addition changed")
        additions.append((acc, headers[acc], row["seq"]))
        accepted.append((acc, row["genus"], row["species"], row["host"], row.get("reference", ""), rel.as_posix()))
    table(output / "accessions_added.tsv", "accession", ((key,) for key in selected))
    table(output / "accepted.tsv", "accession genus species host reference path", accepted)
    table(output / "metadata_review.tsv", "accession genus species reason",
          ((k, entries[k]["genus"], entries[k]["species"], held[k]) for k in sorted(held)))

    decisions, changes = [], []
    print(f"{genus} - additions={len(additions)}", flush=True)
    result = representatives(genus, previous, additions, output, version, work, tool, threads, decisions, changes)
    table(output / "summary.tsv",
          "genus additions previous_representatives uncovered_at_91 clusters_at_91 representatives added removed",
          [result])
    table(output / "decisions.tsv", "genus accession species previous_representative identity_percent covered_at_91",
          decisions)
    table(output / "representative_changes.tsv", "genus accession action", changes)
    g, n, old, _, _, total, added, removed = result
    print(f"Representatives - {old} to {total} (+{added}, -{removed})", flush=True)
    print(f"FASTA/{genus}_{version}.fasta", flush=True)
    lines = [f"## {label} {version}", "",
             "| Additions | Metadata review | Previous representatives | Proposed | Added | Removed |",
             "| ---: | ---: | ---: | ---: | ---: | ---: |",
             f"| {n} | {len(held)} | {old} | {total} | {added} | {removed} |",
             "", f"Base commit `{info['commit'][:8]}`", "",
             f"- `FASTA/{genus}_{version}.fasta`",
             "- `accessions_added.tsv`",
             "- `representative_changes.tsv`"]
    if not selected:
        lines.extend(["", "No eligible additions."])
    if removed:
        lines.extend(["", f"Review {removed} proposed removals in `representative_changes.tsv`."])
    text = "\n".join(lines) + "\n"
    (output / "README.md").write_text(text, encoding="utf-8")
    data = {
        "version": version, "status": "candidate", "commit": info["commit"], "scope": [genus],
        "added": len(selected), "metadata_review": len(held), "previous": OLD,
        "source_sha256": info.get("source_sha256"), "run_id": info.get("run_id"),
        "staging_manifest_sha256": digest(staging / "manifest.json"), "history_sha256": digest(history_path),
        "previous_sha256": {genus: digest(previous[0])},
        "biopython": Bio.__version__, "cd_hit_est_sha256": digest(Path(tool)), "threads": threads,
        "coverage": "Global megablast identity over alignment columns, same species, >=91%",
        "clustering": "CD-HIT-EST at 91% on uncovered additions, then 92% with 2025.3 representatives per genus "
                      "when new clusters are present.",
        "files": hashes(output),
    }
    (output / "manifest.json").write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    return text


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--staging", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rc", type=int, required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    check(args.rc > 0 and args.threads > 0, "Expected positive RC number and thread count")
    check(not args.staging.is_symlink() and not os.path.lexists(args.out), "Unexpected staging or output path")
    staging, out = args.staging.resolve(), args.out.resolve()
    check(ROOT not in out.parents and staging not in out.parents, "Choose an isolated output directory")
    tool = shutil.which("cd-hit-est") or shutil.which("cdhit-est")
    check(tool, "Install cd-hit first")
    version = f"2026.1.rc{args.rc}"
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        work = Path(temp)
        target = work / "candidate" / version
        notes = assemble(staging, version, target, work, tool, args.threads)
        check(not os.path.lexists(out), "Output directory appeared during clustering")
        os.rename(target.parent, out)
    if os.getenv("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as report:
            report.write(notes)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))
