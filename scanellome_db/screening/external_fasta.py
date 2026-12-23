"""Read-only, annotated GenBank CDS exports from the family survey.

An external genus is outside the twelve-genus catalogue. The host class is a
separate observation. No files in this folder are inputs to the candidate DB.
"""

from collections import Counter, defaultdict
import csv
from hashlib import sha256
import re

from ..core import digest, write_fasta, write_tsv
from ..mirror_catalog import CATALOGUE, VERSION, genera, ictv_genus

FOLDER = "external_genera"
COLUMNS = ("accession_version", "genus", "reported_genus", "ictv_genus", "tree_genus",
           "source_genus", "host_class", "host", "status", "reason", "location", "nt", "sha256")


class ExternalSurvey:
    def __init__(self):
        self.cds = {}
        self.host_review = {}
        self.external = genera() - CATALOGUE

    def observe(self, key, record, reported):
        """Keep only annotated CDS, before the current NCBI batch is discarded."""
        genus = ictv_genus(key) or reported
        if genus not in self.external:
            from .host_review import observe
            observe(self.host_review, key, record, reported)
            return
        lineage = record.findtext("GBSeq_taxonomy", "").strip().rstrip(".")
        if "Anelloviridae" not in {name.strip() for name in lineage.split(";")}:
            self.cds[key] = ("", "", "unverified_family")
        elif not record.findtext("GBSeq_sequence"):
            self.cds[key] = ("", "", "missing_sequence")
        else:
            from .external_panel import extract_cds
            self.cds[key] = extract_cds(record, genus)

    def save(self, folder, info, rows, placements):
        directory = folder / FOLDER
        directory.mkdir()
        by_genus, held, manifest = defaultdict(list), Counter(), []
        for row in sorted(rows, key=lambda r: r[1]):
            source, key, reported, _, host, kind = row[:6]
            decision = row[-2]
            ref = ictv_genus(key)
            tree = placements.get(key, ("", ""))[0]
            labels = {g for g in (ref, reported, tree, source if source in CATALOGUE else "") if g}
            if not labels - CATALOGUE:
                continue
            if decision != "PENDING" or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*", key):
                raise ValueError("Invalid external family survey selection")
            genus = next(iter(labels)) if len(labels) == 1 else ""
            seq, location, reason = self.cds.get(key, ("", "", "unconfirmed_genus"))
            if not genus:
                reason = "discordant_taxonomy"
            elif genus not in self.external:
                reason = "unknown_genus"
            elif not ref and not reported:
                reason = "tree_only"
            if reason:
                held[genus or "Conflict"] += 1
                seq = location = ""
            else:
                feature = "VP1" if genus == "Gyrovirus" else "ORF1"
                header = f"{key},GENUS={genus},FEATURE={feature},SOURCE=GenBank,SCOPE=external_survey"
                by_genus[genus].append((header, seq))
            manifest.append((key, genus, reported, ref, tree, source, kind, host,
                             "held" if reason else "exported", reason, location, len(seq),
                             sha256(seq.encode("ascii")).hexdigest() if seq else ""))
        summary = []
        for genus in sorted(by_genus.keys() | held.keys()):
            records = by_genus.get(genus, [])
            name = genus + ".fasta" if records else ""
            if name:
                write_fasta(directory / name, records)
            scope = ("primate_outside_catalogue" if genus == "Chitorquevirus" else
                     "outside_catalogue" if genus in self.external else "review")
            summary.append((genus, scope, len(records), held[genus], name))
        write_tsv(directory / "manifest.tsv", COLUMNS, manifest)
        write_tsv(directory / "summary.tsv", ("genus", "scope", "exported", "held", "file"), summary)
        info[FOLDER] = dict(vmr=VERSION, exported=sum(map(len, by_genus.values())),
                            held=sum(held.values()), genera=len(by_genus),
                            files={p.name: digest(p) for p in sorted(directory.iterdir())})


def verify_external(folder, info):
    """Detect missing, modified or extra outputs. Older snapshots had no export."""
    directory = folder / FOLDER
    if FOLDER not in info and not directory.exists() and not directory.is_symlink():
        return
    manifest = info.get(FOLDER, {})
    required = {"manifest.tsv", "summary.tsv"}
    allowed = required | {g + ".fasta" for g in genera() - CATALOGUE}
    if (directory.is_symlink() or not directory.is_dir() or not isinstance(manifest, dict)
            or manifest.get("vmr") != VERSION or not isinstance(manifest.get("files"), dict)
            or not required <= set(manifest["files"]) <= allowed
            or set(p.name for p in directory.iterdir()) != manifest["files"].keys()
            or any(p.is_symlink() or not p.is_file() or digest(p) != manifest["files"][p.name]
                   for p in directory.iterdir())):
        raise ValueError("Missing or changed external family survey files")
    with (directory / "summary.tsv").open(newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    counts = dict(exported=sum(int(row["exported"]) for row in rows),
                  held=sum(int(row["held"]) for row in rows),
                  genera=len(manifest["files"]) - len(required))
    if any(type(manifest.get(k)) is not int or manifest[k] != count for k, count in counts.items()):
        raise ValueError("Inconsistent external family survey counts")
