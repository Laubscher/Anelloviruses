"""Run ORF scripts in parallel in separate directories."""

from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
from threading import Lock
import time

from .core import (
    InvalidORF1, accession, check_orf_minimum, records, validate_extraction,
    write_fasta, write_tsv,
)

_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

ORF_EXECUTION = {
    "revision": "2026-10-21-orf-parallel1",
    "scripts": ["ORF1.sh", "codon_terminaison_check.sh"],
    "batch_max_sequences": 10,
}


class ScriptProcesses:
    """Stop child processes on failure or Ctrl+C."""

    def __init__(self):
        self.lock = Lock()
        self.cancelled = False
        self.processes = set()

    def run(self, command, work, log, log_path):
        with self.lock:
            if self.cancelled:
                raise RuntimeError("ORF extraction interrupted")
            proc = subprocess.Popen(
                command,
                cwd=work,
                stdout=log,
                stderr=subprocess.PIPE,
                text=True,
                start_new_session=True,
            )
            self.processes.add(proc)
        completed = False
        try:
            _, stderr = proc.communicate()
            completed = True
            if stderr:
                log.write(stderr)
                log.flush()
            if proc.returncode or stderr.strip():
                raise RuntimeError(
                    f"{Path(command[1]).name} failed ({proc.returncode}) - {stderr.strip()[:240]}"
                )
        finally:
            if completed:
                with self.lock:
                    self.processes.discard(proc)

    def cancel(self):
        with self.lock:
            self.cancelled = True
            active = list(self.processes)
        for proc in active:
            try:
                os.killpg(proc.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
        deadline = time.monotonic() + 2
        while time.monotonic() < deadline and any(p.poll() is None for p in active):
            time.sleep(0.02)
        for proc in active:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass


def _short_orfs(genome):
    """Supplement the fingerprinted legacy scripts only below their 1800 nt cutoff."""
    for strand in (genome, genome.translate(_COMPLEMENT)[::-1]):
        for frame in range(3):
            start = None
            for i in range(frame, len(strand) - 2, 3):
                codon = strand[i : i + 3]
                if start is None and codon in {"ATG", "ACG"}:
                    start = i
                elif codon in {"TAG", "TAA", "TGA"}:
                    if start is not None and 1500 <= i + 3 - start < 1800:
                        yield strand[start : i + 3]
                    start = None


def _short_manifest(rows, ids, minimum_by_accession):
    return "".join(
        f"{key}\t{acc}\t1500\t{sha256(rows[i][1].encode()).hexdigest()}\n"
        for i, (key, acc) in enumerate(ids.items())
        if minimum_by_accession.get(acc) == 1500
    )


def extract_batch(rows, start, src, work, controller, minimum_by_accession):
    work.mkdir()
    ids = {
        "Q%08d" % (start + i + 1): accession(header)
        for i, (header, _) in enumerate(rows)
    }
    write_fasta(work / "input.fa", [(key, rows[i][1]) for i, key in enumerate(ids)])
    (work / "ORF.fasta").touch()
    log_path = work / "orf.log"
    with log_path.open("w") as log:
        for command in (
            ["bash", str(src / "ORF1.sh"), "input.fa"],
            ["bash", str(src / "codon_terminaison_check.sh")],
        ):
            controller.run(command, work, log, log_path)
    manifest = _short_manifest(rows, ids, minimum_by_accession)
    if manifest:
        with (work / "ORF_T.fasta").open("a") as out:
            for i, (key, acc) in enumerate(ids.items()):
                if minimum_by_accession.get(acc) == 1500:
                    for seq in _short_orfs(rows[i][1]):
                        out.write(f">{key}\n{seq}\n")
        (work / "short_orfs.tsv").write_text(manifest)
    return read_batch(rows, ids, work, minimum_by_accession=minimum_by_accession)


def read_batch(rows, ids, work, *, minimum_by_accession=None):
    """Apply the same checks to new and existing extraction results."""
    minima = {} if minimum_by_accession is None else minimum_by_accession
    manifest = work / "short_orfs.tsv"
    saved = manifest.read_text() if manifest.exists() else ""
    if saved != _short_manifest(rows, ids, minima):
        raise ValueError("ORF1 minima or inputs changed. Repeat extraction.")
    candidates = {key: set() for key in ids}
    invalid = {}
    genomes = {key: rows[i][1] for i, key in enumerate(ids)}
    for header, seq in records((work / "ORF_T.fasta").read_text()):
        match = re.fullmatch(r"(Q\d+)(?:_ORF1_fr[Aa]me[123])?(?:_rev)?", header)
        if match is None or match[1] not in ids:
            raise RuntimeError("Invalid ORF header - " + header)
        try:
            validate_extraction(seq, header, minimum=minima.get(ids[match[1]], 1800))
        except InvalidORF1 as exc:
            invalid.setdefault(match[1], []).append(str(exc))
            continue
        genome = genomes[match[1]]
        reverse = genome.translate(_COMPLEMENT)[::-1]
        if seq not in genome and seq not in reverse:
            raise RuntimeError("ORF missing from input - " + header)
        candidates[match[1]].add(seq)
    unique, rejected, status = [], [], []
    for key, acc in ids.items():
        seqs = sorted(candidates[key])
        if key in invalid:
            status.append((acc, "invalid_orf1: " + "; ".join(invalid[key]), len(seqs)))
            rejected.extend(
                (acc + "_candidate" + str(i + 1), s) for i, s in enumerate(seqs)
            )
        elif len(seqs) == 1:
            unique.append((acc, seqs[0]))
        else:
            status.append(
                (acc, "no_complete_ORF" if not seqs else "multiple_ORFs", len(seqs))
            )
            rejected.extend(
                (acc + "_candidate" + str(i + 1), s) for i, s in enumerate(seqs)
            )
    return unique, rejected, status


def write_reports(folder, unique, rejected, status):
    write_fasta(folder / "ORF1_candidates.fasta", unique)
    write_fasta(folder / "multiple_ORFs.fasta", rejected)
    write_tsv(folder / "orf_review.tsv", ["accession", "reason", "candidates"], status)


def extract_orfs(rows, src, folder, threads=1, *, minimum_by_accession=None):
    """Apply optional minima keyed by unversioned accession. Absent keys use 1800."""
    if minimum_by_accession is None:
        minimum_by_accession = {}
    if not isinstance(minimum_by_accession, Mapping):
        raise ValueError("Expected an accession to ORF1 minimum mapping")
    minima = dict(minimum_by_accession)
    if minima:
        keys = {accession(header) for header, _ in rows}
        if len(keys) != len(rows):
            raise ValueError("Duplicate accession for ORF1 minimum")
        if not minima.keys() <= keys:
            raise ValueError("Unknown or versioned accession in ORF1 minima")
        for minimum in minima.values():
            check_orf_minimum(minimum)
    if threads < 1:
        raise ValueError("Invalid thread count")
    for command in ("bash", "sed", "tr", "rev", "cut", "cat", "grep", "rm"):
        if shutil.which(command) is None:
            raise RuntimeError("Missing command - " + command)
    src, folder = Path(src).resolve(), Path(folder).resolve()
    work = folder / "orf_work"
    work.mkdir()
    controller = ScriptProcesses()
    batch_size = min(
        ORF_EXECUTION["batch_max_sequences"], max(1, math.ceil(len(rows) / threads))
    )
    batches = [
        (start, rows[start : start + batch_size])
        for start in range(0, len(rows), batch_size)
    ]
    workers = min(threads, len(batches))
    results = [None] * len(batches)
    pool = ThreadPoolExecutor(max_workers=workers) if workers else None
    futures = {}
    completed, last_progress = 0, time.monotonic()
    if batches:
        print(f"ORF1 - records={len(rows)} workers={workers}", flush=True)
    try:
        for index, (start, batch) in enumerate(batches):
            batch_work = work / ("batch_%05d" % (index + 1))
            futures[
                pool.submit(extract_batch, batch, start, src, batch_work, controller, minima)
            ] = index
        for future in as_completed(futures):
            index = futures[future]
            results[index] = future.result()
            completed += len(batches[index][1])
            now = time.monotonic()
            if completed == len(rows) or now - last_progress >= 10:
                print(f"ORF1 - {completed}/{len(rows)}", flush=True)
                last_progress = now
    except BaseException:
        controller.cancel()
        for future in futures:
            future.cancel()
        raise
    finally:
        if pool:
            pool.shutdown(wait=True, cancel_futures=True)
    unique, rejected, status = [], [], []
    with (folder / "orf.log").open("w") as log:
        for index, (accepted, multiple, reviews) in enumerate(results):
            unique.extend(accepted)
            rejected.extend(multiple)
            status.extend(reviews)
            log.write((work / ("batch_%05d" % (index + 1)) / "orf.log").read_text())
    write_reports(folder, unique, rejected, status)
    return unique, status
