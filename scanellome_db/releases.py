"""Build the combined FASTA without publishing it."""

from pathlib import Path
from .config import GENERA, locked, save_json
from .core import digest, read_ictv, write_fasta, write_tsv
from .metadata import annotated_records, fields, previous, version


def assemble_global(repo, output, *, release, inputs=None, genera=None):
    version(release)
    output = repo.output(output)
    genera = list(genera or GENERA.values())
    inputs = inputs or {}
    if set(inputs) - set(genera):
        raise ValueError("An input FASTA belongs to a genus outside the selected scope")
    existing = list(repo.fasta.glob("Anellovirus_*.fasta"))
    if existing and version(release) <= version(
        previous(repo, "Anellovirus").stem.removeprefix("Anellovirus_")
    ):
        raise ValueError(
            "The combined release version must be newer than the previous one"
        )
    records, rows, hashes = {}, [], {}
    with locked(repo.src, shared=True):
        for genus in genera:
            # Each genus keeps its own release number.
            path = Path(inputs[genus]) if genus in inputs else previous(repo, genus)
            label = path.stem.removeprefix(genus + "_")
            if version(label) > version(release) or ".rc" in label:
                raise ValueError(
                    f"Genus version is incompatible with the combined release - {path.name}"
                )
            batch = annotated_records(path, ictv=read_ictv(repo.src))
            if records.keys() & batch.keys() or any(
                fields(h)["GENUS"] != genus for h, _ in batch.values()
            ):
                raise ValueError(
                    "Duplicate accession across genera or inconsistent annotation in "
                    + genus
                )
            records.update(batch)
            rows.append((genus, label, len(batch), str(path)))
            hashes[str(path)] = digest(path)
        if any(digest(Path(path)) != sha for path, sha in hashes.items()):
            raise ValueError("An input FASTA changed during assembly")
        output.mkdir(parents=True)
        target = output / f"Anellovirus_{release}.fasta"
        write_fasta(target, records.values())
        write_tsv(
            output / "summary.tsv",
            ["genus", "version", "representatives", "source"],
            rows,
        )
        save_json(
            output / "run.json",
            dict(
                schema="scanellome-global-v1",
                version=release,
                inputs=hashes,
                representatives=len(records),
                fasta_sha256=digest(target),
            ),
        )
    return target
