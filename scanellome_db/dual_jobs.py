"""Read-only producers and independent stages for paired candidate tree pages."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import sys

from . import group_check, representative_alignments
from .candidate_annotations import export_snapshot
from .candidate_artifacts import REPOSITORY, output_paths
from .candidate_pages import validate_state
from .candidate_state import load_candidate
from .candidate_trees import discover, _index
from .config import GROUPS, save_json, select_genera
from .core import atomic_bytes, digest, records
from .repository import Repository
from .visualization import dual_inference as inference
from .visualization.candidate import _inspect, build_candidate
from .visualization.collect import canonical_fasta, TreeInputError
from .visualization.render_pages import render_preview


def _outputs(**values):
    if "GITHUB_OUTPUT" in os.environ:
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
            for key, value in values.items():
                stream.write(f"{key}={value}\n")


def current(args):
    """Read already committed snapshots without persisting a candidate."""
    repo = Repository(args.repo)
    rev = repo.revision()
    if not re.fullmatch("[a-f0-9]{40}", rev or "") or rev != os.getenv("GITHUB_SHA", rev):
        raise ValueError("Expected the checked-out dispatch commit")
    out, provenance = output_paths(args.out, args.provenance)
    genera = []
    for genus in select_genera([args.genus], include_unclassified=False):
        bundle = load_candidate(repo, genus)
        if bundle and "tree_snapshot.json" in bundle["files"]:
            validate_state(genus, bundle)
            if export_snapshot(repo, genus, bundle, out / genus):
                genera.append(genus)
    if not genera:
        raise ValueError("No committed candidate tree snapshot for this selection")
    provenance.parent.mkdir(parents=True, exist_ok=True)
    save_json(provenance, dict(schema="scanellome-current-candidates-v1", repository=REPOSITORY,
                               source_sha=rev, consumer_sha=rev, ready=True,
                               producer=dict(persisted=True, genera=genera)))
    _outputs(source_sha=rev, ready="true", publish_ready="true")


def _units(repo, folder, genus):
    report, (fasta, labels, _, _) = _inspect(repo.root, folder, alignment="protein-x")
    if not report["ready"] and {x["code"] for x in report["issues"]} != {"insufficient_sequences"}:
        raise TreeInputError(report)
    grouped = genus in GROUPS and report["scope"] == "candidate_sequences"
    if grouped:
        buckets = {group: {} for group in sorted(report["groups"])}
        for key, seq in records(fasta.decode("ascii")):
            buckets[labels[key]["group"]][key] = seq
        for group, seqs in buckets.items():
            if not re.fullmatch("[A-Z]+", group):
                raise ValueError("Unexpected tree group")
            yield "group-" + group.lower(), group, canonical_fasta(seqs), None
        if report["ready"]:
            whole = group_check.whole_inputs(repo.root, folder, genus)
            if whole is not None:
                yield "whole", None, whole[0], whole
    else:
        yield "retained", None, fasta, None


def _catalog(args, repo, origin):
    revision = repo.revision()
    if not revision or origin["source_sha"] != revision:
        raise ValueError("Source checkout differs from the producer commit")
    jobs = {}
    exports = discover(args.input)
    if not exports:
        raise ValueError("No validated exports found")
    for genus, version, folder in exports:
        for suffix, group, fasta, whole in _units(repo, folder, genus):
            unit = genus.lower() + "-" + suffix
            if unit in jobs:
                raise ValueError("Duplicate tree unit")
            count = fasta.count(b">")
            item = dict(unit=unit, genus=genus, version=version, group=group, whole=whole is not None,
                        sequences=count, digest=hashlib.sha256(fasta).hexdigest(),
                        source_sha=revision, export_sha256=digest(folder / "run.json"))
            if count < 4:
                item.update(error="Paired tree display requires at least four accessions.")
            jobs[unit] = (item, folder, fasta, whole)
    return jobs


def _manifest(jobs):
    return {"schema": "scanellome-iq-plan-v1", "units": [entry[0] for entry in jobs.values()]}


def plan(args):
    repo = Repository(args.repo)
    jobs = _catalog(args, repo, json.loads(args.provenance.read_bytes()))
    matrix = []
    output = repo.output(args.out)
    output.mkdir(parents=True)
    for unit, (item, _, fasta, _) in jobs.items():
        if "error" in item:
            print(f"{unit} unavailable: {item['error']}")
            continue
        work = output / unit
        work.mkdir()
        atomic_bytes(work / "input.fa", fasta)
        save_json(work / "unit.json", item)
        matrix.append(dict(unit=unit, digest=item["digest"]))
    # Queue the longest calculations early so the whole tree can run alongside groups.
    matrix.sort(key=lambda entry: jobs[entry["unit"]][0]["sequences"], reverse=True)
    save_json(output / "plan.json", _manifest(jobs))
    _outputs(matrix=json.dumps({"include": matrix}, separators=(",", ":")), planned=str(bool(matrix)).lower())
    print(f"Planned {len(matrix)} paired trees (NT and AA).")


def stage(args):
    work = args.work
    unit = json.loads((work / "unit.json").read_bytes())
    if digest(work / "input.fa") != unit["digest"]:
        raise ValueError("Input checksum differs from the planned unit")
    if args.action == "align":
        policy = unit.get("translation", "protein-x")
        if policy not in ("public", "protein-x"):
            raise ValueError("Unknown translation policy")
        inference.align_job(work, args.threads, translation=policy)
    elif args.action == "infer":
        inference.molecule_job(work, args.threads, molecule=args.molecule)
    else:
        if args.action == "fasttree":
            from .visualization.fast_pair import infer_pair
            infer_pair(work, args.threads, translation=unit.get("translation", "protein-x"))
        else:
            inference.pair_job(work, args.threads)
        args.out.mkdir(parents=True)
        for name in ("unit.json", "align.log", "aligned-aa.fasta", "aligned-codons.fasta",
                     "tree.nwk", "tree-aa.nwk", "iq.json"):
            shutil.copyfile(work / name, args.out / name)


def collect(args):
    """Re-derive the matrix from the trusted inputs before accepting calculation artifacts."""
    repo = Repository(args.repo)
    origin = json.loads(args.provenance.read_bytes())
    jobs = _catalog(args, repo, origin)
    if json.loads((args.plan / "plan.json").read_bytes()) != _manifest(jobs):
        raise ValueError("Tree plan no longer matches its source")
    expected = {k for k, v in jobs.items() if "error" not in v[0]}
    if {p.name for p in args.results.iterdir()} != expected:
        raise ValueError("Missing or unexpected tree pairs")
    for unit in expected:
        folder = args.results / unit
        if (folder.is_symlink() or any(p.is_symlink() for p in folder.iterdir())
                or json.loads((folder / "unit.json").read_bytes()) != jobs[unit][0]):
            raise ValueError("Incorrect or stale paired tree for " + unit)
        if args.require_fasttree and json.loads((folder / "iq.json").read_bytes()).get("engine") != "FastTree":
            raise ValueError("Expected a candidate FastTree pair for " + unit)
    output = repo.output(args.out)
    output.mkdir(parents=True)
    summary = dict(schema="scanellome-candidate-trees-v1", scope="candidate_snapshots", alignment="protein-x",
                   status="ready", provenance=origin, source_revision=repo.revision(), exports=[], whole=[])
    for unit, (item, folder, _, whole) in jobs.items():
        genus, group = item["genus"], item["group"]
        base = output / (genus + "_" + item["version"])
        pair = args.results / unit
        result = dict(item, status="unavailable" if "error" in item else "ready")
        if whole is not None:
            raw = group_check.pair_from_work(pair, genus, *whole)
            base.mkdir(parents=True, exist_ok=True)
            representative_alignments.copy_whole(pair, base, raw)
            save_json(base / "group_review.json", raw)
            summary["whole"].append(result)
            continue
        summary["exports"].append(result)
        if "error" in item:
            continue
        dest = base / ("group-" + group) if group else base
        record = build_candidate(repo.root, folder, dest, group=group, prepared_pair=pair)
        record["preview"]["run_provenance"] = origin
        page = render_preview(record)
        atomic_bytes(dest / "preview.html", page.encode())
        save_json(dest / "tree.json", record)
        result.update(preview=(dest / "preview.html").relative_to(output).as_posix())
    viewer = Path(__file__).parent / "visualization" / "viewer-source.zip"
    atomic_bytes(output / "viewer-source.zip", viewer.read_bytes())
    save_json(output / "summary.json", summary)
    atomic_bytes(output / "index.html", _index(summary).encode())
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    for name, func in (("current", current), ("plan", plan), ("collect", collect),
                       ("align", stage), ("infer", stage), ("pair", stage), ("fasttree", stage)):
        cmd = commands.add_parser(name)
        cmd.set_defaults(func=func)
        if name in {"current", "plan", "collect"}:
            cmd.add_argument("--repo", type=Path, required=True)
            cmd.add_argument("--provenance", type=Path, required=True)
            if name == "current":
                cmd.add_argument("--genus", default="all")
            else:
                cmd.add_argument("--input", type=Path, required=True)
            if name == "collect":
                cmd.add_argument("--plan", type=Path, required=True)
                cmd.add_argument("--results", type=Path, required=True)
                cmd.add_argument("--require-fasttree", action="store_true")
        else:
            cmd.add_argument("--work", type=Path, required=True)
            cmd.add_argument("--threads", type=int, default=4)
            if name == "infer":
                cmd.add_argument("--molecule", choices=("aa", "nt"), required=True)
        if name not in {"align", "infer"}:
            cmd.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        args.func(args)
    except TimeoutError as exc:
        print(str(exc), file=sys.stderr)
        return 75
    return 0


if __name__ == "__main__":
    sys.exit(main())
