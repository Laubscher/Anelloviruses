"""Build the combined FASTA without publishing it."""

import json
from pathlib import Path
import sys

from .candidate_state import SCHEMA, directory
from .config import GENERA, locked, save_json
from .core import digest, read_ictv, write_fasta, write_tsv
from .metadata import annotated_records, fields, previous, version
from .mirror_catalog import require_publishable


def _candidate_warning(repo, genus, release, label, selected_sha):
    """Compare the selected release to the declared snapshot without importing it."""
    try:
        manifest = directory(repo, genus) / "state.json"
        if manifest.is_symlink():
            raise ValueError
        if not manifest.exists():
            return ""
        state = json.loads(manifest.read_bytes())
        if (not isinstance(state, dict) or state.get("schema") != SCHEMA
                or state.get("genus") != genus or not state.get("target_version")):
            raise ValueError
    except (OSError, ValueError, RecursionError):
        return f"{genus} {label} selected. Could not verify candidate metadata."
    if state["target_version"] == release and state.get("representatives_sha256") != selected_sha:
        return (
            f"{genus} {label} selected. The {release} candidate differs from this FASTA. "
            "Check which representatives to include before publication."
        )
    return ""


def assemble_global(repo, output, *, release, inputs=None, genera=None):
    version(release)
    output = repo.output(output)
    genera = list(genera or GENERA.values())
    inputs = inputs or {}
    if set(genera) - set(GENERA.values()) or set(inputs) - set(genera):
        raise ValueError("An input FASTA belongs to a genus outside the selected scope")
    existing = list(repo.fasta.glob("Anellovirus_*.fasta"))
    if existing and version(release) <= version(
        previous(repo, "Anellovirus").stem.removeprefix("Anellovirus_")
    ):
        raise ValueError(
            "The combined release version must be newer than the previous one"
        )
    records, rows, hashes = {}, [], {}
    warnings = []
    with locked(repo.src, shared=True):
        ictv = read_ictv(repo.src)
        for genus in genera:
            # Each genus keeps its own release number.
            path = Path(inputs[genus]) if genus in inputs else previous(repo, genus)
            label = path.stem.removeprefix(genus + "_")
            if version(label) > version(release) or ".rc" in label:
                raise ValueError(
                    f"Genus version is incompatible with the combined release - {path.name}"
                )
            hashes[str(path)] = digest(path)
            batch = annotated_records(path, ictv=ictv)
            require_publishable(batch)
            if records.keys() & batch.keys() or any(
                fields(h)["GENUS"] != genus for h, _ in batch.values()
            ):
                raise ValueError(
                    "Duplicate accession across genera or inconsistent annotation in "
                    + genus
                )
            records.update(batch)
            warning = _candidate_warning(repo, genus, release, label, hashes[str(path)])
            if warning:
                warnings.append(warning)
                print("::warning::" + warning, file=sys.stderr)
            rows.append((genus, label, len(batch), str(path), warning))
        if any(digest(Path(path)) != sha for path, sha in hashes.items()):
            raise ValueError("An input FASTA changed during assembly")
        output.mkdir(parents=True)
        target = output / f"Anellovirus_{release}.fasta"
        write_fasta(target, records.values())
        write_tsv(
            output / "summary.tsv",
            ["genus", "version", "representatives", "source", "warning"],
            rows,
        )
        save_json(
            output / "run.json",
            dict(
                schema="scanellome-global-v1",
                version=release,
                inputs=hashes,
                warnings=warnings,
                representatives=len(records),
                fasta_sha256=digest(target),
            ),
        )
    return target
