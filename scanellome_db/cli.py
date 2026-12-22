"""Command-line interface for the shared database functions."""

import argparse
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
from .config import select_genera, UNCLASSIFIED
from .repository import Repository


def parser():
    cli = argparse.ArgumentParser(
        prog="scanellome-db",
        description="SCANellome Database commands for local use and GitHub Actions",
    )
    commands = cli.add_subparsers(dest="command", required=True)

    def common(name, help):
        p = commands.add_parser(name, help=help)
        p.add_argument("--repo", type=Path, default=Path.cwd(), help="Repository root")
        return p

    p = common("survey", "Screen new Anelloviridae and retain unclassified primate records")
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--genbank", action="store_true", help="Survey the complete family")
    mode.add_argument("--input", type=Path, help="Local TSV with accession, host and genus")
    mode.add_argument("--rescore", type=Path, help="Re-evaluate saved ORF1s without host lookups")
    p.add_argument("--check", action="store_true", help="Count new identifiers without fetching records")
    p.add_argument("--email", default=os.getenv("NCBI_EMAIL", ""))
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--limit", type=int, help="Process at most this many new accessions")
    p.add_argument("--genus-identity", help="Inclusive panel identity percentage. No OUT without this rule.")
    p.add_argument("--record-out", action="store_true",
                   help="Record confirmed exclusions in src/accessions.tsv and refresh its JSON")
    p = common("download", "Search and download NCBI records")
    p.add_argument("genera", nargs="+")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--email", default=os.getenv("NCBI_EMAIL", ""))
    p.add_argument("--check", action="store_true", help="Search without downloading")
    p.add_argument("--family-survey", action="store_true", help="Enable 2026.2 host screening and history audit")
    p = common(
        "import", "Save a snapshot of a local FASTA or previously extracted ORFs"
    )
    p.add_argument("genus")
    p.add_argument("--fasta", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--orf1", action="store_true")
    p.add_argument(
        "--host", default="", help="Known host for sequences without a HOST field"
    )
    p = common("update", "Prepare a classification from downloaded records")
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--keep-intermediates", action="store_true")
    p.add_argument(
        "--apply",
        action="store_true",
        help="Apply the update after successful preparation",
    )
    p = common("apply", "Apply a prepared update without repeating calculations")
    p.add_argument("--run", type=Path, required=True)
    p = common(
        "representatives",
        "Keep existing representatives and add new ones as needed",
    )
    p.add_argument("genera", nargs="+")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--version", required=True)
    p.add_argument(
        "--previous",
        help="Prior version or FASTA file. Defaults to the latest earlier version",
    )
    exclusive = p.add_mutually_exclusive_group()
    exclusive.add_argument(
        "--baseline", type=Path, help="Previous ALL FASTA file for a single genus"
    )
    exclusive.add_argument(
        "--accessions",
        type=Path,
        help="List or TSV with an accession column for a single genus",
    )
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--cdhit", default="cd-hit-est")
    p.add_argument("--cdhit2d", default="cd-hit-est-2d")
    p.add_argument(
        "--qc-only", action="store_true",
        help="Run pre-cluster ORF1 end screening and stop before clustering",
    )
    p.add_argument(
        "--preview",
        action="store_true",
        help="Test with archived labels and report exclusions without creating a release FASTA",
    )
    for name, refresh_only, help_text in (
        ("candidate-update", False, "Process new records and complete the current genus candidates"),
        ("candidate-refresh", True, "Refresh current candidates from accepted database sequences"),
    ):
        p = common(name, help_text)
        p.set_defaults(refresh_only=refresh_only)
        p.add_argument("genera", nargs="+")
        p.add_argument("--out", type=Path, required=True, help="New directory for run reports and tree inputs")
        p.add_argument("--version", help="Target release version; reuse the current candidate target when omitted")
        p.add_argument("--threads", type=int, default=4)
        if not refresh_only:
            p.add_argument("--email", default=os.getenv("NCBI_EMAIL", ""))
            p.add_argument("--input", type=Path, help="Completed download or import snapshot to reuse")
    p = common("candidate-annotate", "Apply saved genotype requests to current candidate clusters")
    p.add_argument("genera", nargs="*", help="Genus names or aliases; omit to process all saved requests")
    p.add_argument("--out", type=Path, required=True, help="New directory for annotation reports and tree inputs")
    p = common(
        "candidate-trees", "Build candidate sequence trees, with separate Alpha/Beta/Gamma groups"
    )
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument(
        "--alignment", choices=["protein-x", "protein"], default="protein-x",
        help="Use X for unresolved candidate amino acids, or require strict protein translation",
    )
    p.add_argument("--provenance", type=Path, help="Producer run provenance JSON")
    p.add_argument("--reuse-pages", type=Path, help="Reuse an identical candidate alignment and tree from a Pages checkout")
    p = common(
        "status", "List database contents and accessions missing from the history"
    )
    p = common(
        "merge", "Preview a candidate species merge. Use --apply to save changes"
    )
    p.add_argument("genus")
    p.add_argument("--from", dest="from_species", nargs="+", required=True)
    p.add_argument("--into", dest="into_species", required=True)
    p.add_argument("--out", type=Path)
    p.add_argument("--apply", action="store_true")
    p = common("global", "Build the combined release without publishing")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--version", required=True)
    p.add_argument(
        "--fasta",
        type=Path,
        action="append",
        default=[],
        help="Genus FASTA file to use instead of the latest version",
    )
    p = common("tree", "Build NT and AA phylogenies with MAFFT and IQ-TREE 2 for Auspice")
    p.add_argument("genus")
    p.add_argument("--version", help="Representative version; defaults to the latest for this genus")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument(
        "--check", action="store_true",
        help="Write an input validation report without aligning or building a tree",
    )
    p = common("recombination", "Screen multiple assignments with MAFFT and 3SEQ")
    p.add_argument("--run", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--mafft", default="mafft")
    p.add_argument("--three-seq", default="3seq")
    p.add_argument("--ptable", type=Path, required=True)
    p = common("registry", "Look up accession statuses and reasons")
    p.add_argument("accessions", nargs="*")
    p.add_argument(
        "--rebuild-json",
        action="store_true",
        help="Rebuild the derived JSON from the TSV",
    )
    p.add_argument(
        "--html", type=Path, help="Export an offline lookup to a new HTML file"
    )
    return cli


def read_accessions(path):
    lines = path.read_text(encoding="utf-8-sig").splitlines()
    if lines and "accession" in lines[0].split("\t"):
        return [r["accession"] for r in csv.DictReader(lines, delimiter="\t")]
    return [line.strip() for line in lines if line.strip() and not line.startswith("#")]


def execute(args):
    repo = Repository(args.repo)
    if args.command in {"candidate-update", "candidate-refresh"}:
        from .candidate_cycle import candidate_cycle

        result = candidate_cycle(
            repo, args.genera, args.out, version=args.version, threads=args.threads,
            email=getattr(args, "email", ""), input=getattr(args, "input", None),
            refresh_only=args.refresh_only,
        )
        print("Candidate run: " + result["status"])
        if result.get("reason"):
            print(result["reason"])
        for item in result.get("exports", []):
            if item.get("error"):
                print(item["genus"] + ": " + item["error"], file=sys.stderr)
        if result["status"] != "skipped":
            print("Run reports: " + str(args.out.absolute()))
        return result
    if args.command == "candidate-annotate":
        from .candidate_annotations import apply_requests

        result = apply_requests(repo, args.out, genera=args.genera or None)
        print("Candidate annotations: " + result["status"])
        for item in result.get("exports", []):
            if item.get("error"):
                print(item["genus"] + ": " + item["error"], file=sys.stderr)
        return result
    if args.command == "candidate-trees":
        from .candidate_trees import build_previews

        return build_previews(
            repo, args.input, args.out, threads=args.threads,
            alignment=args.alignment, provenance=args.provenance,
            **({"reuse_pages": args.reuse_pages} if args.reuse_pages else {}),
        )
    if args.command == "registry":
        from .registry import HEADER, parse, refresh_json, render_lookup
        from .core import accession
        from .config import locked

        if repo.history.name != "accessions.tsv":
            raise ValueError("This checkout still uses the legacy accession history")
        if not args.accessions and not args.rebuild_json and not args.html:
            raise ValueError("Provide accessions, --rebuild-json or --html")
        target = repo.output(args.html) if args.html else None
        with locked(repo.src, shared=not args.rebuild_json):
            data = repo.history.read_bytes()
            rows = parse(data)
            if args.rebuild_json:
                refresh_json(repo.src)
            if target:
                page = render_lookup(data)
                target.parent.mkdir(parents=True, exist_ok=True)
                with target.open("x", encoding="utf-8") as stream:
                    stream.write(page)
        if not args.accessions:
            return
        writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for query in args.accessions:
            key = accession(query)
            row = rows.get(key)
            if row is None:
                writer.writerow([key, "not_found", "", "", "", ""])
            else:
                writer.writerow(
                    [
                        key,
                        row.status,
                        row.reason,
                        int(row.in_database),
                        int(row.in_history),
                        row.source,
                    ]
                )
        return
    if args.command == "survey":
        from .screening.survey import run

        result = run(repo, args)
        print(json.dumps(result, indent=2, sort_keys=True))
        return result
    if args.command == "download":
        from .acquisition import collect

        return collect(
            repo, args.genera, args.out, email=args.email, check_only=args.check,
            **({"family_survey": True} if args.family_survey else {})
        )
    if args.command == "import":
        from .acquisition import import_fasta

        return import_fasta(
            repo, args.genus, args.fasta, args.out, orf1=args.orf1, host=args.host
        )
    if args.command == "update":
        from .pipeline import review

        result = review(
            repo,
            args.input,
            args.out,
            threads=args.threads,
            keep_intermediates=args.keep_intermediates,
            candidate_mode=repo.history.name == "accessions.tsv",
        )
        if args.apply:
            from .application import apply_run

            result = apply_run(repo, args.out)
        return result
    if args.command == "apply":
        from .application import apply_run

        return apply_run(repo, args.run)
    if args.command == "status":
        from .status import database_status

        result = database_status(repo)
        print("Genus\tSequences\tSpecies\tMissing from history")
        for row in result["genera"]:
            print(
                "\t".join(
                    str(row[k])
                    for k in ("genus", "sequences", "species", "missing_in_acc")
                )
            )
        if result.get("registry_counts"):
            print(
                "Registry - "
                + ", ".join(
                    f"{k}={v}" for k, v in sorted(result["registry_counts"].items())
                )
            )
        return result
    if args.command == "merge":
        from .merge import merge_species

        genera = select_genera([args.genus], include_unclassified=False)
        if len(genera) != 1:
            raise ValueError("Each merge requires a single genus")
        return merge_species(
            repo,
            genera[0],
            args.from_species,
            args.into_species,
            output=args.out,
            apply=args.apply,
        )
    if args.command == "representatives":
        from .representatives import build_representatives

        genera = select_genera(args.genera, include_unclassified=False)
        if not genera:
            raise ValueError("Cannot export representatives for Unclassified")
        if len(genera) != 1 and (
            args.baseline
            or args.accessions
            or (args.previous and Path(args.previous).is_file())
        ):
            raise ValueError(
                "Specify a single genus when using a previous file or an explicit accession list"
            )
        repo.output(args.out)
        ids = read_accessions(args.accessions) if args.accessions else None
        return [
            build_representatives(
                repo,
                genus,
                args.out / genus,
                release=args.version,
                previous_fasta=args.previous,
                baseline=args.baseline,
                accessions=ids,
                threads=args.threads,
                cdhit=args.cdhit,
                cdhit2d=args.cdhit2d,
                preview=args.preview,
                qc_only=args.qc_only,
            )
            for genus in genera
        ]
    if args.command == "global":
        from .metadata import annotated_records, fields
        from .releases import assemble_global

        files = {}
        for path in args.fasta:
            names = {fields(h)["GENUS"] for h, _ in annotated_records(path).values()}
            if len(names) != 1 or next(iter(names)) in files:
                raise ValueError("Expected one FASTA file per genus")
            files[next(iter(names))] = path
        return assemble_global(repo, args.out, release=args.version, inputs=files)
    if args.command == "tree":
        from .visualization.trees import build
        from .visualization.collect import inspect_genus, TreeInputError
        from .config import locked, save_json
        from .metadata import previous

        genera = select_genera([args.genus])
        if len(genera) != 1:
            raise ValueError("Each tree requires a single genus")
        release = args.version or previous(repo, genera[0]).stem[len(genera[0]) + 1:]
        if args.check:
            target = repo.output(args.out)
            with locked(repo.src, shared=True):
                report = inspect_genus(repo.root, genera[0], release)
            target.parent.mkdir(parents=True, exist_ok=True)
            save_json(target, report)
            print("Tree input report: " + str(target))
            if not report["ready"]:
                raise TreeInputError(report)
            return report
        try:
            return build(
                repo.root, genera[0], release, repo.revision(), args.out,
                threads=args.threads,
            )
        except TreeInputError as exc:
            target = repo.output(args.out.with_suffix(".inputs.json"))
            target.parent.mkdir(parents=True, exist_ok=True)
            save_json(target, exc.report)
            print("Tree input report: " + str(target))
            raise
    if args.command == "recombination":
        from .recombination import screen_run

        return screen_run(
            repo,
            args.run,
            args.out,
            threads=args.threads,
            mafft=args.mafft,
            three_seq=args.three_seq,
            ptable=args.ptable,
        )


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        execute(args)
    except (
        ValueError,
        RuntimeError,
        OSError,
        KeyError,
        ImportError,
        subprocess.CalledProcessError,
    ) as exc:
        print(f"Error - {exc}", file=sys.stderr)
        return 1
    return 0
