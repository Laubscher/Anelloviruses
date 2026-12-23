"""Build explicitly provisional trees from completed representative exports."""

from collections import Counter
import csv
import datetime
import hashlib
import io
import json
from pathlib import Path
import re
import shutil
import tempfile

from ..config import GENERA, GROUPS, locked, source_fingerprint
from ..core import accession, atomic_bytes
from ..genus_overlay import species_totals
from ..metadata import ALPHA_GROUPS, fields, version
from ..registry import migrate_bytes, parse
from ..repository import Repository
from .collect import TreeInputError, _blocks, _record, canonical_fasta
from .protein import ORF1Error, translate_orf1, translate_preview
from .trees import make, run_tree, tool_version

LABEL = "Provisional tree - review required"
SIDECARS = ("historical_review.tsv", "exclusion_conflicts.tsv", "missing_ictv.tsv", "review_decisions.tsv", "precluster_review.tsv")


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _json(path, data):
    atomic_bytes(path, (json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False) + "\n").encode())


def _inspect(repo_root, export_dir, *, alignment="protein-x", group=None):
    if alignment not in {"protein", "protein-x"}:
        raise ValueError("Choose protein or protein-x candidate alignment")
    if group is not None and not re.fullmatch(r"[A-Z]+", group):
        raise ValueError("Invalid candidate group")
    selected_group = group
    repo = Repository(repo_root)
    export = Path(export_dir).absolute()
    issues, warnings, hashes = [], [], {}
    rows, metadata, annotations, translated = {}, {}, {}, {}
    manifest, genus, release = {}, "unknown", "unknown"
    current_source = current_metadata = None

    def add(code, detail, key="", path="run.json", *, warning=False):
        detail = str(detail).replace(str(export) + "/", "").replace(str(repo.root) + "/", "")
        (warnings if warning else issues).append(dict(code=code, accession=key, path=path, detail=detail))

    def content(name, *, required=True):
        path = export / name
        if not required and not path.exists() and not path.is_symlink():
            return None
        try:
            if export.is_symlink() or path.is_symlink() or not path.is_file():
                raise ValueError("Expected a regular export file")
            data = path.read_bytes()
            hashes[name] = _sha(data)
            return data
        except (OSError, ValueError) as exc:
            add("invalid_export_file", exc, path=name)
            return None

    raw = content("run.json")
    if raw is not None:
        try:
            manifest = json.loads(raw)
            if not isinstance(manifest, dict):
                raise ValueError("Expected an object in run.json")
        except (ValueError, UnicodeError) as exc:
            add("invalid_manifest", exc)
            manifest = {}
    if manifest.get("schema") != "scanellome-representatives-v1":
        add("invalid_manifest", "Expected a completed scanellome-representatives-v1 export")
    genus = manifest.get("genus", genus)
    release = manifest.get("version", release)
    if genus not in GENERA.values():
        add("invalid_genus", "Expected a configured named genus")
    try:
        version(release)
    except (TypeError, ValueError):
        add("invalid_version", "Expected YYYY.n or YYYY.n.rcN")
    if type(manifest.get("preview")) is not bool:
        add("invalid_manifest", "Missing Boolean preview flag")
    if manifest.get("status") in {"running", "failed"}:
        add("incomplete_export", "The representative export is not complete")
    summary = manifest.get("summary")
    if not isinstance(summary, dict):
        summary = {}
        add("invalid_manifest", "Missing representative summary")
    expected = summary.get("final_representatives")
    if type(expected) is not int or expected < 1:
        add("invalid_manifest", "Missing positive final_representatives count")
    if summary.get("genus") != genus:
        add("invalid_manifest", "Summary genus differs from run genus")
    for name in ("source_sha256", "metadata_sha256"):
        if not isinstance(manifest.get(name), str) or not re.fullmatch(r"[a-f0-9]{64}", manifest[name]):
            add("invalid_manifest", "Missing or invalid " + name)

    summary_data = content("summary.tsv")
    if summary_data is not None:
        try:
            summaries = list(csv.DictReader(io.StringIO(summary_data.decode("utf-8-sig")), delimiter="\t"))
            if len(summaries) != 1 or summaries[0].get("genus") != genus or int(summaries[0].get("final_representatives", "")) != expected:
                raise ValueError("summary.tsv differs from run.json")
        except (ValueError, UnicodeError) as exc:
            add("invalid_summary", exc, path="summary.tsv")

    representative_target = "representatives.preview.fasta" if manifest.get("preview") is True else f"{genus}_{release}.fasta"
    snapshot = manifest.get("candidate_tree")
    all_sequences = snapshot is not None
    representative_ids, published_ids, omitted = set(), set(), set()
    if all_sequences:
        if not isinstance(snapshot, dict):
            add("invalid_snapshot", "Expected a candidate tree snapshot object")
            snapshot = {}
        if snapshot.get("schema") != "scanellome-candidate-tree-snapshot-v1" or snapshot.get("fasta") != "candidate_sequences.fasta":
            add("invalid_snapshot", "Unsupported candidate tree snapshot")
        for field, result in (("representatives", representative_ids), ("published_representatives", published_ids)):
            values = snapshot.get(field)
            if not isinstance(values, list) or any(not isinstance(value, str) or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9](?:\.[0-9]+)?", value) for value in values) or len(values) != len(set(values)):
                add("invalid_snapshot", "Invalid " + field)
            else:
                result.update(values)
        for field in ("sha256", "published_fasta_sha256"):
            if not isinstance(snapshot.get(field), str) or not re.fullmatch(r"[a-f0-9]{64}", snapshot[field]):
                add("invalid_snapshot", "Invalid " + field)
        omitted_rows = snapshot.get("omitted_records", [])
        if not isinstance(omitted_rows, list) or any(not isinstance(row, dict) or not isinstance(row.get("accession"), str) or not row.get("reason") for row in omitted_rows):
            add("invalid_snapshot", "Invalid omitted records")
        else:
            omitted = {row["accession"] for row in omitted_rows}
        if selected_group is not None and genus not in GROUPS:
            add("invalid_snapshot", "Group selection is only supported for grouped genera")
    elif selected_group is not None:
        add("invalid_snapshot", "Group selection requires an all-sequence candidate snapshot")
    scope = "candidate_sequences" if all_sequences else "candidate_representatives"
    target = "candidate_sequences.fasta" if all_sequences else representative_target
    safe_name = genus in GENERA.values() and isinstance(release, str) and re.fullmatch(r"20\d{2}\.[1-9]\d*(?:\.rc[1-9]\d*)?", release)
    fasta = content(target) if safe_name else None
    representative_rows = {}
    if all_sequences and safe_name:
        rep_data = content(representative_target)
        if rep_data is not None:
            try:
                for block in _blocks(export / representative_target):
                    header, *lines = block.splitlines()
                    key = header.split(",")[0]
                    tags = fields(header)
                    seq = "".join(line.strip() for line in lines).upper()
                    if key not in omitted:
                        _record(block, export / representative_target)
                    if key in representative_rows:
                        raise ValueError("Duplicate candidate representative accession")
                    representative_rows[key] = (seq, tags)
                if set(representative_rows) != representative_ids or len(representative_rows) != expected:
                    raise ValueError("Representative membership differs from the candidate snapshot")
            except (ValueError, OSError, UnicodeError) as exc:
                add("invalid_snapshot", exc, path=representative_target)
    seen, snapshot_groups = set(), Counter()
    if fasta is not None:
        if all_sequences and _sha(fasta) != snapshot.get("sha256"):
            add("snapshot_checksum", "Candidate sequences differ from the snapshot digest", path=target)
        try:
            # The shared block parser validates paths; individual records are audited independently.
            blocks = _blocks(export / target)
        except (OSError, UnicodeError, ValueError) as exc:
            add("invalid_fasta", exc, path=target)
            blocks = []
        for block in blocks:
            key = block.splitlines()[0].split(",")[0] if block else ""
            try:
                key, tags, seq = _record(block, export / target)
                fields(block.splitlines()[0])
            except ValueError as exc:
                add("invalid_fasta", exc, key, target)
                continue
            if key in seen:
                add("duplicate_accession", "Repeated candidate accession", key, target)
                continue
            seen.add(key)
            if tags["GENUS"] != genus:
                add("candidate_genus", "GENUS differs from the export genus", key, target)
            item = dict(species=tags["SPECIES"], representative=(key in representative_ids) if all_sequences else True)
            if genus in GROUPS:
                if genus == GENERA["alpha"]:
                    groups = {label: group for group, label in ALPHA_GROUPS.items()}
                    group = groups.get(tags["GROUP"])
                else:
                    group = "NA" if tags["GROUP"] == "n/a" else tags["GROUP"]
                    if not re.fullmatch(r"[A-Z]+", group):
                        group = None
                if group is None:
                    add("candidate_group", "Unrecognized GROUP label", key, target)
                else:
                    item["group"] = group
                    snapshot_groups[group] += 1
            if all_sequences and key in representative_rows and representative_rows[key] != (seq, tags):
                add("representative_snapshot", "Representative sequence or annotations differ from the accepted snapshot", key, target)
            if selected_group is not None and item.get("group") != selected_group:
                continue
            rows[key], annotations[key], metadata[key] = seq, tags, item
            try:
                if alignment == "protein":
                    translate_orf1(seq, key)
                peptide, coding, diagnostics = translate_preview(seq, key)
                translated[key] = diagnostics
                for diagnostic in diagnostics:
                    if diagnostic["severity"] == "warning":
                        add(diagnostic["code"], diagnostic["detail"], key, target, warning=True)
            except ORF1Error as exc:
                add(exc.code, exc, key, target)
    if all_sequences:
        if snapshot.get("groups", {}) != dict(snapshot_groups):
            add("candidate_group_count", "Group counts differ from the snapshot descriptor", path=target)
        missing = representative_ids - seen - omitted
        if missing:
            add("candidate_count", "Representatives absent from the tree snapshot without omission diagnostics: " + ", ".join(sorted(missing)), path=target)
        if seen & omitted:
            add("invalid_snapshot", "Omitted records are present in the tree snapshot", path=target)
        if omitted:
            add("omitted_records", f"{len(omitted)} record(s) omitted from the candidate tree; see snapshot diagnostics", path=target, warning=True)
    elif len(rows) != expected:
        add("candidate_count", f"Expected {expected} representatives; read {len(rows)}", path=target)
    if len(rows) < 2:
        add("insufficient_sequences", "A candidate tree requires at least two accessions", path=target)

    try:
        data = repo.history.read_bytes() if repo.history.name == "accessions.tsv" else migrate_bytes(repo.root)
        registry = parse(data)
        for key in rows:
            entry = registry.get(accession(key))
            if entry and entry.status in {"excluded", "review", "deferred"}:
                add("curation_" + entry.status, entry.reason, key, path=str(repo.history.relative_to(repo.root)), warning=entry.status != "excluded")
    except (OSError, UnicodeError, ValueError) as exc:
        add("invalid_registry", exc, path="src")

    for name in SIDECARS:
        sidecar = content(name, required=False)
        if sidecar is None:
            continue
        try:
            table = list(csv.DictReader(io.StringIO(sidecar.decode("utf-8-sig")), delimiter="\t"))
            relevant = [row for row in table if row.get("accession") in rows or "accession" not in row]
            if relevant:
                add("export_review_notes", f"{len(relevant)} review row(s); consult the export sidecar", path=name, warning=True)
        except (ValueError, UnicodeError) as exc:
            add("invalid_review_sidecar", exc, path=name)
    if manifest.get("review_sha256"):
        data = content("review.json")
        if data is not None and _sha(data) != manifest["review_sha256"]:
            add("review_checksum", "review.json differs from the export manifest", path="review.json")
    try:
        current_source = source_fingerprint(repo.src)
        current_metadata = repo.metadata_fingerprint()
        for key, actual in (("source_sha256", current_source), ("metadata_sha256", current_metadata)):
            if manifest.get(key) != actual:
                add("stale_" + key.removesuffix("_sha256"), "Repository inputs changed after representative export; tree describes the exported snapshot", warning=True)
    except (OSError, ValueError) as exc:
        add("repository_fingerprint", exc, path="src")
    order = lambda row: (row["path"], row["accession"], row["code"], row["detail"])
    issues.sort(key=order)
    warnings.sort(key=order)
    group_counts = dict(sorted(Counter(m["group"] for m in metadata.values() if "group" in m).items()))
    provenance = dict(
        input_kind=scope, source_label=export.name,
        files=dict(sorted(hashes.items())), fasta=target,
        export_source_sha256=manifest.get("source_sha256"),
        export_metadata_sha256=manifest.get("metadata_sha256"),
        current_source_sha256=current_source, current_metadata_sha256=current_metadata,
        review_sha256=manifest.get("review_sha256"), revision=repo.revision(),
    )
    if all_sequences:
        provenance["candidate_tree"] = snapshot
    if selected_group is not None:
        provenance["group"] = selected_group
    representative_count = sum(item["representative"] for item in metadata.values())
    diagnostic_counts = Counter(row["code"] for entries in translated.values() for row in entries)
    translation = dict(
        policy="protein-x" if alignment == "protein-x" else "strict",
        counts=dict(
            sequences=len(translated),
            x_codons=diagnostic_counts["ambiguous_codon"] + diagnostic_counts["internal_stop_masked"],
            ambiguous_codons=diagnostic_counts["ambiguous_codon"],
            internal_stops=diagnostic_counts["internal_stop_masked"],
            noncanonical_starts=diagnostic_counts["noncanonical_start"],
            missing_terminal_stops=diagnostic_counts["missing_terminal_stop"],
            terminal_stops_removed=diagnostic_counts["terminal_stop_removed"],
        ),
        diagnostics_by_accession=dict(sorted(translated.items())),
    )
    labels = Counter(m["species"] for m in metadata.values())
    report = dict(
        schema="scanellome-candidate-tree-inputs-v1", genus=genus, version=release,
        lifecycle="candidate", scope=scope, alignment=alignment,
        translation=translation,
        ready=not issues, tree_status="ready" if not issues else "blocked", counts=dict(sequences=len(rows), representatives=representative_count,
            species=len(species_totals(labels)), unique_sequences=len(set(rows.values())),
            issues=len(issues), warnings=len(warnings)),
        groups=group_counts, issues=issues, warnings=warnings, provenance=provenance,
    )
    if all_sequences:
        report["new_representatives"] = sorted((set(rows) & representative_ids) - published_ids)
    if selected_group is not None:
        report["group"] = selected_group
    stats = dict(n=len(rows), r=representative_count, sp=len(labels), unique=report["counts"]["unique_sequences"], rep_version=release)
    if group_counts:
        stats["groups"] = group_counts
    return report, (canonical_fasta(rows), metadata, stats, annotations)


def inspect_candidate(repo_root, export_dir, *, alignment="protein-x", group=None):
    """Audit a representative export without altering its proposed records."""
    return _inspect(repo_root, export_dir, alignment=alignment, group=group)[0]


def build_candidate(repo_root, export_dir, output_dir, *, threads=2, alignment="protein-x", group=None, prepared_pair=None):
    """Build a review artifact without applying curation or publishing a release."""
    if threads < 1:
        raise ValueError("Expected a positive thread count")
    if alignment not in {"protein", "protein-x"}:
        raise ValueError("Choose protein or protein-x candidate alignment")
    repo = Repository(repo_root)
    output = repo.output(output_dir)
    with locked(repo.src, shared=True):
        report, (fasta, metadata, stats, annotations) = _inspect(repo.root, export_dir, alignment=alignment, group=group)
        output.mkdir(parents=True)
        _json(output / "inputs.json", report)
        _json(output / "provenance.json", report["provenance"])
        if not report["ready"]:
            raise TreeInputError(report)
        try:
            with tempfile.TemporaryDirectory(prefix="candidate-tree-") as temporary:
                folder = Path(temporary) / report["genus"]
                folder.mkdir()
                (folder / "input.fa").write_bytes(fasta)
                _json(folder / "metadata.json", metadata)
                date = datetime.datetime.now(datetime.timezone.utc).date().isoformat()
                outputs = ["tree.nwk", "aligned-aa.fasta", "aligned-codons.fasta"]
                if prepared_pair is None:
                    mafft = tool_version(["mafft", "--version"])
                    fasttree = tool_version(["FastTree", "-help"])
                    run_tree(folder, threads, translation="protein-x" if alignment == "protein-x" else "strict")
                    result = make(folder, stats, report["version"], report["provenance"]["revision"], date, mafft, fasttree)
                    inference = f"FastTree {fasttree} (GTR + CAT) inferred the nucleotide tree"
                else:
                    from .dual_trees import candidate_record
                    outputs.extend(("tree-aa.nwk", "iq.json"))
                    for name in [*outputs, "align.log"]:
                        shutil.copyfile(Path(prepared_pair) / name, folder / name)
                    result = candidate_record(folder, stats, report, date)
                    mafft = result["aligner"]
                    inference = result["json"]["meta"]["description"]
                after, _ = _inspect(repo.root, export_dir, alignment=alignment, group=group)
                if after != report:
                    report["issues"].append(dict(code="inputs_changed", accession="", path="run.json", detail="Candidate inputs or repository curation changed during tree construction"))
                    report["counts"]["issues"] = len(report["issues"])
                    report["ready"] = False
                    raise TreeInputError(report)
                result["preview"] = dict(label=LABEL, input_kind=report["scope"], candidates=stats["n"], references=0, source_label=Path(export_dir).name)
                if report["scope"] == "candidate_sequences":
                    result["preview"]["new_representatives"] = len(report["new_representatives"])
                if group is not None:
                    result["preview"]["group"] = group
                result["provenance"] = report["provenance"]
                result["proposed_metadata"] = annotations
                result["species"] = species_totals(result["species"])
                result["alignment"] = alignment
                result["translation"] = report["translation"]
                result["preview"]["warnings"] = [
                    "X is an alignment placeholder, not validation of an ORF or classification."
                ] if alignment == "protein-x" else []
                if report["warnings"]:
                    result["preview"]["warnings"].append(f"{len(report['warnings'])} review diagnostic(s); see inputs.json.")
                meta = result["json"]["meta"]
                group_label = " group " + group if group is not None else ""
                meta["title"] = f"{report['genus']}{group_label} {report['version']} - {LABEL}"
                meta.setdefault("scanellome", {})["lifecycle"] = "candidate"
                meta.setdefault("colorings", []).append({"key": "genotype", "title": "Genotype", "type": "categorical"})
                if group is not None:
                    meta["display_defaults"]["color_by"] = "species"
                snapshot_description = (
                    f"This tree contains all {stats['n']} retained sequences{group_label} from the candidate snapshot, including {stats['r']} representatives. "
                    if report["scope"] == "candidate_sequences" else
                    f"This tree contains all {stats['n']} candidate representatives from the exported snapshot, not all sequences in the genus. "
                )
                meta["description"] = (
                    f"**{LABEL}.** " + snapshot_description +
                    "Species, group, host and ICTV annotations are proposed export labels. No curation, sequence correction or publication was performed. "
                    f"MAFFT {mafft} ({result['method']}) aligned translated ORF1 proteins using {alignment}. "
                    + ("Ambiguous codons and certain internal stops were represented by X only in the protein alignment. Observed start residues were retained without forcing methionine. X does not validate an ORF or classification. " if alignment == "protein-x" else "Strict complete-ORF translation was required. ")
                    + "Every aligned residue was projected to its original nucleotide codon; a terminal codon was excluded only when guaranteed to encode stop. No frame correction or nucleotide replacement was performed. "
                    f"{inference}, midpoint-rooted for display. See inputs.json for review diagnostics."
                )
                pending = [result["json"]["tree"]]
                while pending:
                    node = pending.pop()
                    pending.extend(node.get("children", []))
                    if node["name"] in annotations:
                        if report["scope"] == "candidate_sequences":
                            representative = metadata[node["name"]]["representative"]
                            status = "Other accession"
                            if representative:
                                status = "New candidate representative" if node["name"] in report["new_representatives"] else "Published representative"
                            node["node_attrs"]["candidate_status"] = {"value": status}
                        for field in ("HOST", "ICTV", "GENOTYPE"):
                            node["node_attrs"][field.lower()] = {"value": annotations[node["name"]][field]}
                if report["scope"] == "candidate_sequences":
                    from .tip_history import mark_from_export
                    mark_from_export(result, repo.root)
                result = json.loads(json.dumps(result, ensure_ascii=False, allow_nan=False))
                for name in outputs:
                    atomic_bytes(output / name, (folder / name).read_bytes())
                _json(output / "tree.json", result)
            report["tree_status"] = "built"
            _json(output / "inputs.json", report)
            return result
        except BaseException as exc:
            report["tree_status"] = "blocked" if isinstance(exc, TreeInputError) else "failed"
            report["error"] = str(exc)
            _json(output / "inputs.json", report)
            raise
