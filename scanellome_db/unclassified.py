"""Derive a provisional download from the current registry and Unclassified ledger."""

import csv
from functools import lru_cache
from io import StringIO
import json
from pathlib import Path
import re

from .config import UNCLASSIFIED
from .core import accession
from .genus_queue import projection_routes
from .no_hit import _review_orf
from .registry import parse
from .review_reasons import _cases
from .sample_metadata import ACCESSION, validate_samples

PREFIX = "candidates/Unclassified/"
INDEX = "candidates/index.html"
LISTING = "candidates/unclassified.html"
DOWNLOAD = "candidates/Unclassified.fasta"
SOURCES = "config/unclassified_sources.tsv"


def local_reader(root):
    root = Path(root).resolve()

    def read(name):
        path = root / name
        if path.resolve() != path or path.is_symlink():
            raise ValueError("Invalid candidate path: " + name)
        return path.read_bytes() if path.is_file() else None

    return read


def export(read, *, manual=()):
    """One verified ORF1 per eligible hold, without creating a reference taxon."""
    read = lru_cache(maxsize=None)(read)
    raw = read(PREFIX + "review.json")
    if raw is None:
        return [], b""
    review = json.loads(raw)
    if review.get("genus") != UNCLASSIFIED or review.get("schema") != "scanellome-candidate-review-v1":
        raise ValueError("Invalid Unclassified review ledger")
    registry = read("src/accessions.tsv")
    if registry is None:
        raise ValueError("Missing registry for Unclassified candidates")
    from .screening.host_review import HOLD
    entries = parse(registry)
    holds = {k for k, e in entries.items() if e == HOLD}
    routes = projection_routes(read, entries, manual)
    samples = validate_samples(json.loads(read(PREFIX + "samples.json") or b"{}"))
    rows, fasta = [], []
    for acc, key, row, items in sorted(_cases(review, species_reviews=True)):
        host_review = row["reasons"] == ["host_review"] and (acc in holds or acc in manual)
        if (not host_review and routes.get(acc) != UNCLASSIFIED
                or acc in review.get("monitored", {}) or acc.startswith("NODE_")):
            continue
        name = row["sequence_file"]
        if not re.fullmatch(r"sequences/[0-9a-f]{64}\.fasta", name):
            raise ValueError("Invalid Unclassified review path")
        seq = _review_orf({name: read(PREFIX + name)}, acc, key, row)
        versions = {header for _, item in items if "download" in item["kinds"]
                    for header in item.get("headers", ()) if ACCESSION.fullmatch(header)
                    and accession(header) == acc}
        version = next(iter(versions)) if len(versions) == 1 else acc
        if host_review:
            version = row["source_version"]
            if not ACCESSION.fullmatch(version) or accession(version) != acc:
                raise ValueError("Invalid host review version")
        sample = samples.get(version, {})
        host = sample.get("source_host", "NA")
        tag = "_".join(host.split())
        if host == "NA" or not re.fullmatch(r"[A-Za-z0-9._-]+", tag):
            tag = "n/a"
        rows.append(dict(accession=acc, version=version, length=len(seq), host=host,
                         country=sample.get("country"), date=sample.get("collection_date"),
                         isolate=sample.get("isolate")))
        if host_review:
            rows[-1].update(host_review=True, name=row.get("genbank_name", ""))
        elif row["reasons"] != ["no_hit"]:
            rows[-1]["review_reason"], = row["reasons"]
            if "recombination" in row:
                rows[-1]["recombination"] = {k: row["recombination"][k]
                                             for k in ("status", "species", "sequence_sha256")}
        if row.get("projection_evidence"):
            rows[-1]["projection_evidence"] = row["projection_evidence"]
        if row.get("genus_hint"):
            rows[-1]["genus_hint"] = row["genus_hint"]
        fasta.append(f">{acc},GENUS=Unclassified,GROUP=n/a,SPECIES=Unclassified,"
                     f"GENOTYPE=n/a,HOST={tag},ICTV=False\n{seq}\n")
    data = "".join(fasta).encode("ascii")
    from . import candidate_fasta
    if hasattr(candidate_fasta, "check_fasta_scope"):
        candidate_fasta.check_fasta_scope(data)
    return rows, data


def add_sources(rows, raw):
    """Show study labels for exact source versions, never use them for assignment."""
    if not raw:
        return
    sources = {}
    for item in csv.DictReader(StringIO(raw.decode("utf-8-sig")), delimiter="\t"):
        version = item["accession_version"]
        if (version in sources or not ACCESSION.fullmatch(version) or "." not in version
                or not re.fullmatch(r"10\.[0-9]{4,9}/[a-zA-Z0-9._/-]+", item["doi"])
                or item["partial"] not in ("0", "1") or not item["genbank_orf1_nt"].isdigit()):
            raise ValueError("Invalid Unclassified source: " + version)
        sources[version] = item
    for row in rows:
        if row["version"] in sources:
            row["study"] = sources[row["version"]]


def attach(pages, files, read, *, revision=None, specimens=None):
    """Refresh the listing and download together, outside all genus counts."""
    from .unclassified_view import link, render

    pages = Path(pages)
    if read(PREFIX + "review.json") is None and not (pages / DOWNLOAD).exists():
        return
    if revision:
        from .unclassified_curation import inventory, unassigned_fasta
        rows, context = inventory(read, revision)
        fasta = unassigned_fasta(rows)
        from .unclassified_evidence import annotate
        annotate(rows, read)
        count = sum(row["current"]["status"] in ("open", "deferred") for row in rows)
    else:
        rows, fasta = export(read)
        add_sources(rows, read(SOURCES))
        count, context = len(rows), None
    if specimens:
        for row in rows:
            row["sample_type"] = specimens.get(row["version"], {}).get("sample_type")
    files[DOWNLOAD] = fasta
    files[LISTING] = render(rows, context=context).encode()
    index = pages / INDEX
    if index.is_symlink() or index.parent.is_symlink():
        raise ValueError("Unsafe candidate index")
    if INDEX in files or index.is_file():
        original = files[INDEX].decode() if INDEX in files else index.read_text(encoding="utf-8")
        page = link(original, count)
        if revision and count:
            download = '<a download href="Unclassified.fasta">Download FASTA</a>'
            n = fasta.count(b">")
            page = page.replace(download, download.replace("Download FASTA", f"Without a genus ({n:,}) - FASTA")
                                if n else "")
        files[INDEX] = page.encode()
    return rows


class CandidateDownload:
    """Pin both templates to the same committed data, even for an older tree job."""

    def __init__(self, service):
        self.service = service
        self.snapshot = None

    def _inputs(self):
        return self.service.git("ls-tree", "origin/dev", "--", "src/accessions.tsv", "candidates", SOURCES,
                                "curation/unclassified", "config/unclassified_placements.json", "mirror/family.tsv",
                                "config/specimen_metadata.jsonl")

    def specimens(self):
        from .specimen_view import display_index
        if not self.service.git("ls-tree", "origin/dev", "--", "config/specimen_metadata.jsonl"):
            return {}
        return display_index(read=lambda name: self.service.blob("origin/dev", name))

    def plan(self, pages, files, *, specimens=None):
        self.snapshot = self._inputs()
        if self.snapshot:
            ref = self.service.git("rev-parse", "origin/dev").decode().strip()
            from .specimen_view import candidate_references, display_index
            def read(name):
                return self.service.blob(ref, name)
            if specimens is None:
                specimens = display_index(read=read)
            rows = attach(pages, files, read, revision=ref, specimens=specimens)
            candidate_references(pages, files, rows or [], specimens)
        return files

    def verify(self):
        if self.snapshot != self._inputs():
            raise ValueError("Candidate records changed before publication. Refresh the candidate interface.")


def publish(repo, token):
    """Refresh from committed dev files independently of tree calculations."""
    from .candidate_actions import git_credentials
    from .publication import GitHub, Publisher

    if not token:
        raise ValueError("Set GH_TOKEN to publish candidate downloads")
    service = Publisher(repo)
    download = CandidateDownload(service)

    def fetch():
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")

    def planner(pages):
        fetch()
        return download.plan(pages, {})

    def before_push(_pages):
        fetch()
        download.verify()

    with git_credentials(token):
        return service.commit_pages(GitHub("Laubscher/Anelloviruses", token), planner,
                                    "Refresh Unclassified candidates", before_push=before_push)


if __name__ == "__main__":
    import argparse
    import os

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--publish-pages", action="store_true", required=True)
    parser.parse_args()
    publish(Path.cwd(), os.environ.get("GH_TOKEN"))
