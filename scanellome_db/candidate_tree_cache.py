"""Reuse verified candidate trees when only host or genotype annotations changed."""

import base64
from copy import deepcopy
import gzip
import json
from pathlib import Path
import re
import zlib

from .candidate_pages import record_hashes, validate_tree
from .config import locked, save_json
from .core import atomic_bytes, records
from .repository import Repository
from .visualization.candidate import LABEL, _inspect
from .visualization.tree_assets import restore_alignments


def _cached_record(pages, genus, group):
    root = Path(pages).absolute()
    suffix = "-" + group.lower() if group is not None else ""
    path = root / "candidates" / (genus.lower() + suffix + ".html")
    if any(parent.is_symlink() for parent in (path, *path.parents)):
        raise ValueError("Candidate cache paths cannot contain symlinks")
    if not path.is_file() or path.stat().st_size > 512 * 1024 * 1024:
        raise ValueError("Missing or oversized candidate cache")
    match = re.search(r'id="payload">([^<]+)</script>', path.read_text(encoding="utf-8"))
    if not match:
        raise ValueError("Missing candidate tree payload")
    return restore_alignments(path, json.loads(match[1])["sets"][genus.lower()])


def _updated_record(old, report, fasta, stats, annotations):
    genus, group = report["genus"], report.get("group")
    if (old.get("name") != genus or old.get("alignment") != report["alignment"] or
            old.get("preview", {}).get("input_kind") != "candidate_sequences" or
            old.get("preview", {}).get("group") != group or
            old.get("version") != report["version"] or old.get("repVersion") != report["version"]):
        raise ValueError("Candidate cache scope differs")
    prior = old.get("candidate_snapshot", {})
    if prior.get("group") != group:
        raise ValueError("Candidate cache group differs")
    dna = dict(records(fasta.decode("ascii")))
    old_tags = old["proposed_metadata"]
    if set(old_tags) != set(dna) or set(prior.get("records", {})) != set(dna):
        raise ValueError("Candidate cache accession set differs")
    if record_hashes({key: (sequence, old_tags[key]) for key, sequence in dna.items()}) != prior["records"]:
        raise ValueError("Candidate cache full sequences differ")
    for key, tags in annotations.items():
        if ({field: value for field, value in tags.items() if field not in {"GENOTYPE", "HOST"}} !=
                {field: value for field, value in old_tags[key].items() if field not in {"GENOTYPE", "HOST"}}):
            raise ValueError("Candidate cache non-editable metadata differs")
    if (old.get("n") != stats["n"] or old.get("r") != stats["r"] or
            old.get("unique") != stats["unique"] or old.get("groups", {}) != stats.get("groups", {})):
        raise ValueError("Candidate cache counts differ")
    updated = deepcopy(old)
    for name in ("candidate_snapshot", "candidate_publication", "annotation_context", "annotation_error",
                 "curation_context", "exemplars"):
        updated.pop(name, None)
    # The cross-group report belongs to the previous publication, not this group export.
    from .visualization.full_tree import review_coloring
    review_coloring(updated["json"], {})
    pending = [updated["json"]["tree"]]
    while pending:
        node = pending.pop()
        pending.extend(node.get("children", []))
        if node["name"] in annotations:
            if node.get("children"):
                raise ValueError("Candidate accession is not a tree tip")
            for field in ("GENOTYPE", "HOST", "ICTV"):
                if node["node_attrs"].get(field.lower(), {}).get("value") != old_tags[node["name"]][field]:
                    raise ValueError("Candidate cache tip annotations disagree")
            for field in ("HOST", "GENOTYPE"):
                node["node_attrs"][field.lower()] = {"value": annotations[node["name"]][field]}
    original = old.get("provenance", {}).get("reused_tree") or {
        "revision": old.get("revision"), "state_sha256": prior.get("state_sha256"),
        "updated": old["json"]["meta"].get("updated"),
    }
    updated["revision"] = report["provenance"]["revision"]
    updated["provenance"] = deepcopy(report["provenance"])
    updated["provenance"]["reused_tree"] = original
    updated["proposed_metadata"] = annotations
    updated["translation"] = report["translation"]
    updated["preview"] = dict(
        label=LABEL, input_kind="candidate_sequences", candidates=stats["n"], references=0,
        source_label=report["provenance"]["source_label"], reused_tree=True,
        new_representatives=len(report["new_representatives"]),
        warnings=["X is an alignment placeholder, not validation of an ORF or classification."]
        if report["alignment"] == "protein-x" else [],
    )
    if report["warnings"]:
        updated["preview"]["warnings"].append(f"{len(report['warnings'])} review diagnostic(s); see inputs.json.")
    if group is not None:
        updated["preview"]["group"] = group
    meta = updated["json"]["meta"]
    meta.setdefault("scanellome", {})["annotation_revision"] = updated["revision"]
    meta["colorings"] = [row for row in meta.get("colorings", []) if row.get("key") != "genotype"]
    meta["colorings"].append({"key": "genotype", "title": "Genotype", "type": "categorical"})
    snapshot = report["provenance"]["candidate_tree"]
    table = validate_tree(
        updated, genus, {"all_sequences_sha256": snapshot["sha256"], "target_version": report["version"]},
        {key: (sequence, annotations[key]) for key, sequence in dna.items()}, snapshot=snapshot, group=group,
    )
    return updated, table


def reuse_candidate(repo_root, export_dir, output_dir, pages, *, alignment="protein-x", group=None):
    """Return a reused tree, or None so a cache miss uses the regular builder."""
    cached = reuse_preview(repo_root, export_dir, output_dir, pages, alignment=alignment, group=group)
    return cached[0] if cached is not None else None


def reuse_preview(repo_root, export_dir, output_dir, pages, *, alignment="protein-x", group=None):
    """Keep the comparison table computed during validation for the offline viewer."""
    repo = Repository(repo_root)
    with locked(repo.src, shared=True):
        try:
            report, (fasta, _metadata, stats, annotations) = _inspect(repo.root, export_dir, alignment=alignment, group=group)
            if not report["ready"] or report["scope"] != "candidate_sequences":
                return None
            old = _cached_record(pages, report["genus"], group)
            updated, table = _updated_record(old, report, fasta, stats, annotations)
            from .visualization.tip_history import mark_from_export
            mark_from_export(updated, repo.root)
            after, _ = _inspect(repo.root, export_dir, alignment=alignment, group=group)
            if after != report:
                return None
            alignments = {name: gzip.decompress(base64.b64decode(updated["fasta"][name], validate=True)) for name in ("aa", "codons")}
        except (OSError, ValueError, KeyError, TypeError, AttributeError, EOFError, RecursionError, UnicodeError, zlib.error):
            return None
        output = repo.output(output_dir)
        output.mkdir(parents=True)
        report["tree_status"] = "reused"
        report["reused_tree"] = updated["provenance"]["reused_tree"]
        save_json(output / "inputs.json", report)
        save_json(output / "provenance.json", updated["provenance"])
        save_json(output / "tree.json", updated)
        atomic_bytes(output / "tree.nwk", updated["newick"].encode("utf-8"))
        for name, data in alignments.items():
            atomic_bytes(output / ("aligned-" + name + ".fasta"), data)
        return updated, table
