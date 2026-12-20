"""Build isolated tree previews from completed representative exports."""

from collections import Counter
from html import escape
import json
from pathlib import Path
import re
import subprocess

from .config import GENERA, GROUPS, save_json
from .core import atomic_bytes
from .repository import Repository


SCHEMA = "scanellome-representatives-v1"
VERSION = re.compile(r"20[0-9]{2}\.[1-9][0-9]*(?:\.rc[1-9][0-9]*)?")


def _read_json(path):
    if path.is_symlink() or not path.is_file() or path.stat().st_size > 16 * 1024 * 1024:
        raise ValueError("Expected a regular JSON file no larger than 16 MiB: " + str(path))
    value = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(value, dict):
        raise ValueError("Expected a JSON object: " + str(path))
    return value


def discover(input_dir):
    """Find representative exports; classification/download outputs are not trees."""
    root = Path(input_dir).absolute()
    if root.is_symlink() or not root.is_dir():
        raise ValueError("Expected a candidate export directory")
    root = root.resolve()
    exports = []
    for path in sorted(root.rglob("run.json")):
        if any(
            parent.is_symlink()
            for parent in (path, *path.parents)
            if parent == root or root in parent.parents
        ):
            raise ValueError("Candidate export contains a symlink")
        data = _read_json(path)
        if data.get("schema") != SCHEMA:
            continue
        genus, version = data.get("genus"), data.get("version")
        if genus not in GENERA.values() or not isinstance(version, str) or not VERSION.fullmatch(version):
            raise ValueError("Unsupported genus or candidate version in " + str(path))
        exports.append((genus, version, path.parent))
    duplicates = [key for key, count in Counter((g, v) for g, v, _ in exports).items() if count > 1]
    if duplicates:
        raise ValueError("Multiple exports for the same candidate; select one input directory: " + str(duplicates))
    return exports


def _index(summary):
    rows = []
    for item in summary["exports"]:
        label = escape(item["genus"] + (" group " + item["group"] if item.get("group") else "") + " " + item["version"])
        status = escape(item["status"])
        if item["status"] == "ready":
            link = f'<a href="{escape(item["preview"], quote=True)}">Open tree preview</a>'
        else:
            link = escape(item.get("error", "Input review required"))
        rows.append(f"<tr><td>{label}</td><td>{status}</td><td>{link}</td></tr>")
    message = (
        "No completed representative exports were found. Classification and download results alone do not define a candidate representative tree."
        if not rows else
        "These trees describe candidate snapshots. Sequence trees include retained accessions; grouped genera have one tree per group. They are not published releases. Proposed species labels require review."
    )
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8">'
        '<meta name="viewport" content="width=device-width,initial-scale=1">'
        '<meta http-equiv="Content-Security-Policy" content="default-src \'none\'; style-src \'unsafe-inline\'; base-uri \'none\'; form-action \'none\'">'
        '<title>SCANellome candidate tree previews</title>'
        '<style>body{font:16px system-ui,sans-serif;max-width:1100px;margin:3rem auto;padding:0 1rem;line-height:1.5}'
        'table{border-collapse:collapse;width:100%}th,td{padding:.7rem;text-align:left;border-bottom:1px solid #ccc;vertical-align:top}'
        'a{color:#075ca4}td:last-child{overflow-wrap:anywhere}</style>'
        '<h1>Candidate tree previews</h1><p><strong>Provisional - review required</strong></p>'
        f'<p>{escape(message)}</p><table><thead><tr><th>Candidate</th><th>Status</th><th>Result</th></tr></thead>'
        '<tbody>' + "".join(rows) + '</tbody></table><p><a href="summary.json">Run summary and provenance</a></p></html>'
    )


def build_previews(repo, input_dir, output_dir, *, threads=2, alignment="protein-x", provenance=None, reuse_pages=None):
    """Produce review HTML and diagnostics without changing any source or release."""
    from .visualization.candidate import build_candidate, inspect_candidate
    from .visualization.render_pages import render_preview

    repository = repo if isinstance(repo, Repository) else Repository(repo)
    if threads < 1:
        raise ValueError("Expected a positive thread count")
    if alignment not in {"protein", "protein-x"}:
        raise ValueError("Expected protein or protein-x alignment")
    source = Path(input_dir).resolve()
    output = repository.output(output_dir)
    if source == output or source in output.parents or output in source.parents:
        raise ValueError("Keep preview output separate from candidate input")
    origin = _read_json(Path(provenance)) if provenance else {}
    exports = discover(Path(input_dir))
    summary = {
        "schema": "scanellome-candidate-trees-v1",
        "scope": "candidate_snapshots",
        "alignment": alignment,
        "status": "skipped" if not exports else "ready",
        "source_revision": repository.revision(),
        "provenance": origin,
        "exports": [],
    }
    expected_revision = origin.get("source_sha")
    if expected_revision and expected_revision != summary["source_revision"]:
        raise ValueError("Source checkout differs from the producer commit")
    output.mkdir(parents=True)
    for genus, version, folder in exports:
        base = genus + "_" + version
        manifest = _read_json(folder / "run.json")
        all_sequences = "candidate_tree" in manifest
        groups = [None]
        if all_sequences and genus in GROUPS:
            report = inspect_candidate(repository.root, folder, alignment=alignment)
            groups = sorted(report["groups"]) or [None]
        for group in groups:
            key = base + ("/group-" + group if group else "")
            destination = output / key
            result = {"genus": genus, "version": version, "input": str(folder.relative_to(source))}
            if group is not None:
                result["group"] = group
            try:
                if all_sequences and genus in GROUPS and group is None:
                    raise ValueError("No retained candidate groups are available for tree construction")
                options = dict(threads=threads, alignment=alignment)
                if group is not None:
                    options["group"] = group
                cached = None
                if reuse_pages is not None and all_sequences:
                    from .candidate_tree_cache import reuse_preview
                    cached = reuse_preview(repository.root, folder, destination, reuse_pages,
                                           alignment=alignment, group=group)
                if cached is None:
                    record = build_candidate(repository.root, folder, destination, **options)
                    table = None
                else:
                    record, table = cached
                record.setdefault("preview", {})["run_provenance"] = origin
                page = render_preview(record, cached_comparison=table) if table is not None else render_preview(record)
                atomic_bytes(destination / "preview.html", page.encode("utf-8"))
                save_json(destination / "tree.json", record)
                result.update(status="ready", preview=key + "/preview.html", sequences=record["n"])
                if record["preview"].get("reused_tree"):
                    result["reused_tree"] = True
            except (ValueError, RuntimeError, OSError, KeyError, subprocess.SubprocessError) as exc:
                destination.mkdir(parents=True, exist_ok=True)
                expected_empty = hasattr(exc, "report") and {row["code"] for row in exc.report["issues"]} == {"insufficient_sequences"}
                result.update(status="unavailable" if expected_empty else ("blocked" if hasattr(exc, "report") else "failed"), error=str(exc))
                save_json(destination / "error.json", {"status": result["status"], "error": str(exc)})
                if not expected_empty:
                    summary["status"] = "incomplete"
            summary["exports"].append(result)
    if any(item["status"] == "ready" for item in summary["exports"]):
        viewer_source = Path(__file__).parent / "visualization" / "viewer-source.zip"
        atomic_bytes(output / "viewer-source.zip", viewer_source.read_bytes())
    save_json(output / "summary.json", summary)
    atomic_bytes(output / "index.html", _index(summary).encode("utf-8"))
    print("Candidate tree previews: " + str(output))
    if summary["status"] == "incomplete":
        raise RuntimeError("Some candidate trees need review; see " + str(output / "index.html"))
    return summary
