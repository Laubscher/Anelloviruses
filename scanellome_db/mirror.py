"""Taxonomy audit separate from the candidate and release stores.

The automatic report uses accession and taxonomic metadata. An optional
local, previously curated rooted tree can add proposals for review.
"""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import tempfile
import zipfile

from .config import UNCLASSIFIED, save_json
from .core import accession, digest, write_tsv
from .mirror_catalog import CATALOGUE, VERSION, VMR_HASH, exemplars, genera, ictv_genus
from .mirror_view import COLUMNS, write_view

REPORTS = ("audit.tsv", "review.tsv", "index.html", "summary.json")
LIMIT = 64 * 1024 * 1024


def classify(key, reported, source, placement=("", "")):
    """Evaluate independent sources without considering the declared host."""
    ref = ictv_genus(key)
    tree, detail = placement
    original = source if source in CATALOGUE else ""
    labels = {g for g in (ref, reported, original, tree) if g}
    evidence = []
    if ref:
        evidence.append("ICTV exemplar " + VERSION)
    if reported:
        evidence.append("GenBank")
    if original and original != reported:
        evidence.append("Search " + original)
    if detail:
        evidence.append("Tree " + (tree + " " if tree else "") + detail)
    if len(labels) > 1:
        status, reason, target = "Conflict", "Inconsistent genera. Review separately.", ""
    elif ref:
        status, reason, target = "ICTV exemplar", "Exact accession in the VMR.", ref
    elif tree:
        status, reason, target = "Tree proposal", "Check the clade before accepting.", tree
    elif reported in genera():
        status, reason, target = "Reported only", "GenBank genus without independent confirmation.", reported
    else:
        status, target = "Unresolved", ""
        reason = ("Genus absent from this VMR." if reported else
                  "No independent genus assignment. This is not a negative match.")
    scope = "catalogue" if target in CATALOGUE else "external" if target else "unresolved"
    suggestion = tree if tree and not ref and target else ""
    return ref, suggestion, scope, status, reason, " / ".join(evidence) or "No genus evidence"


def _project(raw):
    from .screening.family import COLUMNS as SURVEY
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), delimiter="\t", strict=True)
    columns = tuple(next(reader, ()))
    if columns not in (SURVEY, COLUMNS):
        raise ValueError("Unexpected family survey columns")
    rows, seen = {}, set()
    for fields in reader:
        if len(fields) != len(columns):
            raise ValueError("Malformed family survey")
        if columns == COLUMNS:
            # An old mirror is an observation, never trusted classification evidence.
            key, reported, host, _, _, _, _, _, _, decision, _, source = fields
        else:
            source, key, reported, _, _, host, _, _, _, _, decision, _ = fields
        if (not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*", key)
                or accession(key) in seen or source not in CATALOGUE | {UNCLASSIFIED}
                or (reported and not re.fullmatch(r"[A-Z][a-zA-Z0-9-]*virus", reported))
                or host not in {"primate", "non_primate", "unknown"}
                or decision not in {"KEEP", "NAMED", "PENDING", "RETRY", "LEGACY"}):
            raise ValueError(f"Invalid family survey metadata at line {reader.line_num}")
        seen.add(accession(key))
        rows[key] = (reported, source, host, decision)
    return rows


def tree_evidence(root, keys):
    """The optional taxonomy tree contains accession labels only."""
    path = root / "config/family_taxonomy.nwk"
    if not path.exists() and not path.is_symlink():
        return {}, {}
    if path.parent.is_symlink():
        raise ValueError("Invalid taxonomy configuration directory")
    from .mirror_tree import placements
    return placements(path, set(keys))


def build(raw, output, *, tree=None, pending_only=False, evidence=None):
    items = _project(raw)
    if pending_only:
        items = {k: r for k, r in items.items() if r[-1] == "PENDING"}
    placed, coverage = evidence or ({}, {})
    if tree is not None:
        from .mirror_tree import placements
        placed, coverage = placements(tree, set(items))
    tree_sha = coverage.get("tree_sha256")
    rows, held, review = [], [], []
    for key, (reported, source, host, decision) in sorted(items.items()):
        result = classify(key, reported, source, placed.get(key, ("", "not covered" if tree_sha else "")))
        scope, status = result[2:4]
        flagged = (status in {"Conflict", "Tree proposal"}
                   or (scope == "catalogue" and host != "primate")
                   or (scope == "external" and host == "primate"))
        row = (key, reported, host, *result, decision, "Review" if flagged else "", source)
        rows.append(row)
        if decision == "PENDING":
            held.append(row)
        if flagged:
            review.append(row)
    summary = dict(
        schema="scanellome-mirror-v1", vmr=VERSION, vmr_sha256=VMR_HASH,
        survey_sha256=hashlib.sha256(raw).hexdigest(), tree_sha256=tree_sha,
        review=len(review), tree_coverage=coverage, pending_only=pending_only, total=len(rows),
        exemplars=len(exemplars()), genera=len(genera()), catalogue_genera=len(CATALOGUE),
        scopes=dict(Counter(r[5] for r in rows)), statuses=dict(Counter(r[6] for r in rows)),
        pending_scopes=dict(Counter(r[5] for r in held)),
        pending_statuses=dict(Counter(r[6] for r in held)),
    )
    output.mkdir(exist_ok=True)
    write_tsv(output / "audit.tsv", COLUMNS, rows)
    write_tsv(output / "review.tsv", COLUMNS, review)
    write_view(output / "index.html", output / "audit.tsv")
    save_json(output / "summary.json", summary)
    return summary


def checkpoint(folder, info, evidence):
    from .screening.family import REPORT
    out = folder / "mirror"
    out.mkdir()
    summary = build((folder / REPORT).read_bytes(), out, evidence=evidence)
    info["mirror"] = dict(sha256={name: digest(out / name) for name in REPORTS},
                          review=summary["review"], scopes=summary["scopes"], pending_scopes=summary["pending_scopes"],
                          vmr_sha256=VMR_HASH)
    print("Taxonomy audit -", summary["scopes"], flush=True)


def verify(folder, info):
    out = folder / "mirror"
    manifest = info.get("mirror", {})
    if (out.is_symlink() or not out.is_dir()
            or set(p.name for p in out.iterdir()) != set(REPORTS)
            or any((out / f).is_symlink() or not (out / f).is_file() for f in REPORTS)
            or manifest.get("vmr_sha256") != VMR_HASH
            or manifest.get("sha256") != {f: digest(out / f) for f in REPORTS}):
        raise ValueError("Missing or changed family survey mirror")
    summary = json.loads((out / "summary.json").read_bytes())
    if (summary["survey_sha256"] != info["family_survey_sha256"]
            or summary["review"] != manifest.get("review")
            or summary["scopes"] != manifest.get("scopes")
            or summary["pending_scopes"] != manifest.get("pending_scopes")
            or summary["total"] != sum(info["family_counts"].values())):
        raise ValueError("Inconsistent family survey mirror")


def _read_survey(path):
    # Never extract the archive or read any of the sequence files.
    if not zipfile.is_zipfile(path):
        if path.stat().st_size > LIMIT:
            raise ValueError("Family survey too large")
        return path.read_bytes()
    with zipfile.ZipFile(path) as archive:
        def take(name):
            entries = [f for f in archive.infolist() if f.filename == "input/" + name]
            if len(entries) != 1 or entries[0].file_size > LIMIT:
                raise ValueError("Expected one bounded archive entry for " + name)
            return archive.read(entries[0])
        raw = take("family_survey.tsv")
        snapshot = json.loads(take("snapshot.json"))
        if (not snapshot.get("family_survey") or snapshot.get("status") != "complete"
                or snapshot.get("family_survey_sha256") != hashlib.sha256(raw).hexdigest()):
            raise ValueError("Incomplete or changed family survey")
        return raw


def archive_local(path, home, *, tree=None, pending_only=False):
    """Immutable, idempotent local snapshots. Keep previous versions for review."""
    home = home.expanduser().resolve()
    if any((p / ".git").exists() or (p / "scanellome_db").is_dir() for p in (home, *home.parents)):
        raise ValueError("Keep the local taxonomy mirror outside the repository")
    raw = _read_survey(path)
    home.mkdir(parents=True, exist_ok=True, mode=0o700)
    with tempfile.TemporaryDirectory(dir=home) as temp:
        out = Path(temp) / "report"
        summary = build(raw, out, tree=tree, pending_only=pending_only)
        key = hashlib.sha256(b"".join(bytes.fromhex(digest(out / f)) for f in REPORTS)).hexdigest()
        target = home / key
        if target.is_symlink():
            raise ValueError("Invalid mirror destination")
        if target.exists():
            if (set(f.name for f in target.iterdir()) != set(REPORTS)
                    or any((target / f).is_symlink() or digest(target / f) != digest(out / f)
                           for f in REPORTS)):
                raise ValueError("Existing mirror was changed")
        else:
            out.rename(target)
    return target, summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="family_survey.tsv, audit.tsv or screened checkpoint ZIP")
    parser.add_argument("--home", type=Path, default=Path.home() / ".local/share/SCANellome/mirror")
    parser.add_argument("--pending-only", action="store_true", help="Only records held at family selection")
    parser.add_argument("--tree", type=Path, help="Existing rooted ORF1 protein taxonomy in Newick (local only)")
    args = parser.parse_args()
    out, summary = archive_local(args.input, args.home, tree=args.tree, pending_only=args.pending_only)
    print(json.dumps(summary, indent=2))
    print(out / "index.html")


if __name__ == "__main__":
    main()
