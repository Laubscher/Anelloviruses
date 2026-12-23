"""Historical annotations and numeric version selection by genus."""

from collections import defaultdict
from pathlib import Path
import csv
import re
from .config import GENERA, genus_directories
from .core import accession, read_fasta, read_ictv

FIELDS = ("GENUS", "GROUP", "SPECIES", "GENOTYPE", "HOST", "ICTV")
SPECIES_METADATA = "missing_or_conflicting_species_metadata"
ALPHA_GROUPS = dict(
    A="1", B="2", C="3", D="3a", E="3b", F="3c", G="4", H="5", J="6", K="7", NA="n/a"
)


def version(value):
    match = re.fullmatch(r"(20\d{2})\.([1-9]\d*)(?:\.rc([1-9]\d*))?", value)
    if not match:
        raise ValueError(f"Expected YYYY.n or YYYY.n.rcN, got {value}")
    return int(match[1]), int(match[2]), int(match[3]) if match[3] else float("inf")


def fields(header, *, strict=True):
    items = [item.partition("=") for item in header.split(",")[1:]]
    if len({x[0] for x in items}) != len(items) or any(
        not eq or not val for _, eq, val in items
    ):
        raise ValueError("Invalid header - " + header)
    result = {k: v for k, _, v in items}
    if strict and (tuple(result) != FIELDS or result["ICTV"] not in {"True", "False"}):
        raise ValueError("Incomplete SCANellome fields - " + header)
    return result


def annotated_records(path, *, ictv=None):
    result = {}
    for header, seq in read_fasta(path):
        acc = accession(header)
        parsed = fields(header, strict=False)
        if tuple(parsed) == FIELDS[:-1] and ictv is not None:
            matches = {
                official
                for folder, official in ictv.items()
                if species_name(parsed["GENUS"], folder) == parsed["SPECIES"]
            }
            if len(matches) != 1:
                raise ValueError(
                    "Cannot determine ICTV status from the lookup table for " + header
                )
            header += ",ICTV=" + str(matches.pop())
        fields(header)
        if acc in result:
            raise ValueError("Duplicate accession - " + acc)
        result[acc] = (header, seq)
    if not result:
        raise ValueError("Empty annotated FASTA - " + str(path))
    return result


def previous(repo, genus, selected=None, *, before=None):
    if selected:
        path = Path(selected)
        if not path.is_file():
            path = repo.fasta / f"{genus}_{selected}.fasta"
        if not path.is_file():
            raise ValueError(f"Missing previous FASTA - {path}")
        return path
    found = []
    for path in repo.fasta.glob(genus + "_*.fasta"):
        label = path.stem[len(genus) + 1 :]
        if not re.fullmatch(r"20\d{2}\.[1-9]\d*", label):
            continue
        key = version(label)
        if before is None or key < version(before):
            found.append((key, path))
    if not found:
        raise ValueError(f"No previous FASTA for {genus}. Specify --previous")
    return max(found)[1]


def canonical_group(genus, group):
    """The old He/Sade FASTAs repeated GENUS for the ungrouped database."""
    if genus in (GENERA["he"], GENERA["sade"]) and group == genus:
        return "n/a"
    return group


def prior(repo, genus, selected=None):
    path = previous(repo, genus, selected)
    records = annotated_records(path, ictv=read_ictv(repo.src))
    metadata = defaultdict(set)
    for header, _ in records.values():
        f = fields(header)
        if f["GENUS"] != genus:
            raise ValueError("Inconsistent GENUS field in " + str(path))
        metadata[f["SPECIES"]].add((canonical_group(genus, f["GROUP"]), f["GENOTYPE"], f["ICTV"]))
    return path, records, metadata


def species_name(genus, folder):
    return (
        folder.replace(genus + "-", genus + "_", 1).replace("%", "/").replace("&", "/")
    )


def group_name(genus, database):
    suffix = database.removeprefix("db_" + genus).lstrip("-") or "NA"
    if genus == GENERA["alpha"]:
        if suffix not in ALPHA_GROUPS:
            raise ValueError("Unknown Alpha group - " + suffix)
        return ALPHA_GROUPS[suffix]
    return "n/a" if suffix == "NA" else suffix


def annotation(row, metadata, ictv):
    genus, folder = row["genus"], row["species"]
    species = species_name(genus, folder)
    group = group_name(genus, row["database"])
    options = metadata.get(species, set())
    if not options or {v[0] for v in options} != {group}:
        return "", SPECIES_METADATA
    status = ictv.get(folder.replace("&", "%"))
    if status is None:
        return "", "missing_ictv_status"
    status = str(status).lower().capitalize()
    if status not in {"True", "False"}:
        return "", "invalid_ictv_status"
    if {v[2].lower() for v in options} != {status.lower()}:
        return "", "ictv_conflict"
    host = "_".join(row["host"].strip().split())
    if not host:
        return "", "host_unverified"
    values = (genus, group, species, "n/a", host, status)
    return row["accession"] + "".join(f",{k}={v}" for k, v in zip(FIELDS, values)), ""


def accession_filename(repo, acc, host):
    """Keep the original host code in individual FASTA filenames."""
    host = "_".join(host.strip().split())
    if host == "Homo_sapiens":
        return acc + ".fasta"
    with (repo.src / "lookUpTable/HOST.csv").open(
        encoding="utf-8-sig", newline=""
    ) as stream:
        codes = sorted(
            code
            for code, name in csv.reader(stream)
            if name == host and re.fullmatch(r"[A-Za-z0-9_-]+", code)
        )
    if not codes:
        return None
    return acc + "." + codes[0] + ".fasta"


def individual_accession(genus, path):
    """Read an accession from an individual file, including historical Beta names."""
    stem = path.name.partition(".")[0]
    if genus == "Betatorquevirus" and stem.startswith("Torque_teno_mini_virus_"):
        legacy = re.fullmatch(r"Betatorquevirus-homini([0-9]+)", path.parent.name)
        if legacy:
            match = re.fullmatch(rf"Torque_teno_mini_virus_{legacy[1]}_([A-Z][A-Z0-9_]*[0-9])\.fasta", path.name)
            if match:
                return match[1]
    return stem


def database_records(repo, genus, historical, *, preview_labels=None):
    """Export src and keep previous genotypes when their context matches."""
    ictv = read_ictv(repo.src)
    archived = defaultdict(set)
    if preview_labels is not None:
        for header, _ in historical.values():
            f = fields(header)
            archived[f["GENUS"], f["GROUP"], f["SPECIES"]].add(f["ICTV"])
    documented_genotypes = defaultdict(set)
    for csv_path in sorted((repo.root / "CSV").glob(genus + "_*.csv")):
        with csv_path.open(encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                if (
                    not {
                        "GENBANK",
                        "GENUS",
                        "GROUP",
                        "GENOTYPE",
                        "HOST",
                        "Sequence ORF1",
                    }
                    <= row.keys()
                ):
                    continue
                if row["GENOTYPE"] in ("", "n/a"):
                    continue
                key = (
                    row["GENBANK"],
                    row["GENUS"],
                    row["GROUP"],
                    row["HOST"].replace(" ", "_"),
                    row["Sequence ORF1"].upper(),
                )
                documented_genotypes[key].add(row["GENOTYPE"])
    hosts = {}
    with (repo.src / "lookUpTable/HOST.csv").open(
        encoding="utf-8-sig", newline=""
    ) as stream:
        for code, host in csv.reader(stream):
            if code in hosts and hosts[code] != host:
                raise ValueError("Conflicting host assignments for " + code)
            hosts[code] = host
    result, annotations = {}, []
    for root in genus_directories(repo.src, genus):
        for path in sorted(root.glob("*/*.fasta")):
            rows = read_fasta(path)
            if len(rows) != 1 or path.is_symlink():
                raise ValueError("Expected an individual FASTA file - " + str(path))
            header, seq = rows[0]
            acc = accession(header)
            names = path.name.split(".")
            if preview_labels is not None:
                names[0] = individual_accession(genus, path)
            if acc in result or names[0] != acc or len(names) not in (2, 3):
                raise ValueError("Inconsistent individual file - " + str(path))
            host = "Homo_sapiens" if len(names) == 2 else hosts[names[1]]
            sp = path.parent.name
            group = group_name(genus, root.name)
            species = species_name(genus, sp)
            if sp in ictv:
                status = str(ictv[sp])
            else:
                labels = archived[genus, group, species]
                if preview_labels is None or len(labels) != 1:
                    raise ValueError("Missing ICTV status for " + sp)
                status = next(iter(labels))
                preview_labels[group, sp] = status
            values = dict(
                zip(
                    FIELDS,
                    (
                        genus,
                        group,
                        species,
                        "n/a",
                        host,
                        status,
                    ),
                )
            )
            if acc in historical:
                previous_fields = fields(historical[acc][0])
                if all(
                    previous_fields[k] == values[k]
                    for k in ("GENUS", "GROUP", "SPECIES", "HOST")
                ):
                    values["GENOTYPE"] = previous_fields["GENOTYPE"]
            documented = documented_genotypes.get(
                (acc, genus, values["GROUP"], host, seq), set()
            )
            if len(documented) > 1 or (
                documented
                and values["GENOTYPE"] != "n/a"
                and values["GENOTYPE"] not in documented
            ):
                raise ValueError("Conflicting documented genotypes for " + acc)
            if acc not in historical and documented:
                values["GENOTYPE"] = next(iter(documented))
            result[acc] = (acc + "".join(f",{k}={v}" for k, v in values.items()), seq)
            annotations.append(
                (
                    acc,
                    path.relative_to(repo.root).as_posix(),
                    "project_default" if len(names) == 2 else "filename",
                    values["GENOTYPE"],
                )
            )
    return result, annotations
