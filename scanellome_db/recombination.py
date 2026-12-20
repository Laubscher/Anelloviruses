"""Screen for possible ORF1 mosaics without making taxonomic decisions."""

from collections import defaultdict
import csv
from dataclasses import dataclass
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import tempfile
import zipfile

from .align import prepare_sequence
from .core import SPECIES_BOUNDARY
from .config import save_json
from .core import accession, digest, read_fasta, write_fasta, write_tsv

SCREEN_METHOD = {
    "revision": "2026-10-21-recombination1",
    "scope": "ORF1 records with >69% identity to multiple species in the groups or genera examined",
    "panel": "Five closest distinct nucleotide sequences per matching species from the database before the run",
    "alignment": "MAFFT G-INS-i protein alignment with BLOSUM62 and one thread, followed by codon projection without the terminal stop",
    "test": "3SEQ with the query as the only child and all ordered panel pairs as possible parents",
    "threshold": "Dunn-Sidak within each panel, then a threshold of 0.05 / number of queries screened",
    "interpretation": "Screening a selected panel can neither confirm nor rule out recombination",
    "decision": "No assignment, merge, permanent exclusion or registry entry",
}


def run_command(command, folder, stdout_path, stderr_path, timeout=900):
    """Stop child processes on interruption."""
    with stdout_path.open("w") as stdout, stderr_path.open("w") as stderr:
        proc = subprocess.Popen(
            command,
            cwd=folder,
            stdout=stdout,
            stderr=stderr,
            stdin=subprocess.DEVNULL,
            start_new_session=True,
        )
        try:
            code = proc.wait(timeout=timeout)
        except BaseException:
            for sig in (signal.SIGTERM, signal.SIGKILL):
                try:
                    os.killpg(proc.pid, sig)
                except ProcessLookupError:
                    pass
            proc.wait()
            raise
    if code:
        detail = (stderr_path.read_text() or stdout_path.read_text())[-1500:].strip()
        raise RuntimeError(
            "%s failed (exit code %s). See %s and %s. %s"
            % (Path(command[0]).name, code, stdout_path.name, stderr_path.name, detail)
        )


@dataclass(frozen=True)
class ScreenTools:
    mafft: str
    three_seq: str
    ptable: Path
    versions: dict

    @classmethod
    def check(cls, mafft, three_seq, ptable):
        paths = []
        for executable in (mafft, three_seq):
            path = shutil.which(str(executable))
            if path is None:
                raise ValueError("Missing screening tool - " + str(executable))
            paths.append(str(Path(path).resolve()))
        if ptable is None or not ptable.is_file():
            raise ValueError("Specify an existing 3SEQ table with --ptable FILE")
        ptable = ptable.resolve()
        versions = {}
        with tempfile.TemporaryDirectory(prefix="anello-recombination-check-") as tmp:
            folder = Path(tmp)
            for name, executable, flag in (
                ("mafft", paths[0], "--version"),
                ("3seq", paths[1], "-version"),
            ):
                out, err = folder / (name + ".out"), folder / (name + ".err")
                run_command([executable, flag], folder, out, err, timeout=30)
                versions[name] = (out.read_text() + err.read_text()).strip()
            # Check the table and output format before ORF extraction.
            write_fasta(
                folder / "parents.fasta",
                [("P1", "A" * 60 + "C" * 60), ("P2", "G" * 60 + "T" * 60)],
            )
            write_fasta(folder / "child.fasta", [("Q", "A" * 60 + "T" * 60)])
            run_command(
                [
                    paths[1],
                    "-f",
                    "parents.fasta",
                    "child.fasta",
                    "-ptable",
                    str(ptable),
                    "-id",
                    "check",
                    "-noprompt",
                ],
                folder,
                folder / "console.log",
                folder / "stderr.log",
                60,
            )
            parse_results(
                folder / "check.3s.rec.csv", folder / "check.3s.log", "Q", "A" * 120
            )
        versions["ptable_sha256"] = digest(ptable)
        versions["mafft_executable"] = paths[0]
        versions["3seq_executable"] = paths[1]
        return cls(paths[0], paths[1], ptable, versions)


def read_alignment(path):
    rows, header, parts = {}, None, []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                if header in rows:
                    raise ValueError("Duplicate alignment ID - " + header)
                rows[header] = "".join(parts).upper()
            header, parts = line[1:].split()[0], []
        elif line.strip():
            if header is None:
                raise ValueError("Missing alignment header")
            parts.append(line.strip())
    if header is not None:
        if header in rows:
            raise ValueError("Duplicate alignment ID - " + header)
        rows[header] = "".join(parts).upper()
    if not rows or len({len(s) for s in rows.values()}) != 1 or not all(rows.values()):
        raise ValueError("Empty alignment or inconsistent sequence lengths")
    return rows


def project_codons(proteins, sequences):
    if set(proteins) != set(sequences):
        raise ValueError("The aligner changed sequence IDs")
    projected = {}
    for acc, aligned in proteins.items():
        seq = sequences[acc]
        if aligned.replace("-", "") != prepare_sequence(seq).protein:
            raise ValueError("Protein changed during alignment - " + acc)
        offset, codons = 0, []
        for aa in aligned:
            codons.append("---" if aa == "-" else seq[offset : offset + 3])
            if aa != "-":
                offset += 3
        projected[acc] = "".join(codons)
        if projected[acc].replace("-", "") != seq[:-3]:
            raise ValueError("Incomplete projection - " + acc)
    return projected


def parse_results(csv_path, log_path, query, aligned_query):
    if not csv_path.is_file() or not log_path.is_file():
        raise ValueError(
            "Missing or incompatible 3SEQ output. Expected .3s.rec.csv format"
        )
    log = log_path.read_text()
    counts = {}
    for name, label in (
        ("tested", "triples tested"),
        ("exact", "p-values computed exactly"),
        ("approximated", "p-values approximated (HS)"),
        ("skipped", "p-values not computed"),
    ):
        match = re.search(r"Number of " + re.escape(label) + r"\s*:\s*(\d+)", log)
        if not match:
            raise ValueError("Incomplete 3SEQ log - " + label)
        counts[name] = int(match[1])
    if (
        counts["tested"] == 0
        or sum(counts[k] for k in ("exact", "approximated", "skipped"))
        != counts["tested"]
    ):
        raise ValueError("Inconsistent 3SEQ test count")
    coordinates, position = [0], 0
    for base in aligned_query:
        position += base != "-"
        coordinates.append(position)
    with csv_path.open(newline="") as handle:
        reader = csv.reader(handle)
        header = next(reader, [])
        required = {
            "P_name",
            "Q_name",
            "C_name",
            "HS?",
            "log10(p)",
            "DS(p)",
            "breakpoints",
            "min_rec_length",
        }
        if not required <= set(header):
            raise ValueError("Unexpected 3SEQ columns")
        records = []
        for row in reader:
            if not row:
                continue
            if len(row) < len(header):
                raise ValueError("Truncated 3SEQ row")
            item = dict(
                zip(header, row)
            )  # The final DS(p) column uses scientific notation.
            if item["C_name"] != query:
                raise ValueError("Unexpected child in 3SEQ output")
            p = float(item["DS(p)"])
            if not math.isfinite(p) or not 0 <= p <= 1:
                raise ValueError("Invalid 3SEQ p-value")
            alternatives = row[header.index("breakpoints") :]
            mapped = []
            for option in alternatives:
                ranges = []
                for segment in option.split("&"):
                    match = re.fullmatch(r"\s*(\d+)-(\d+)\s*", segment)
                    if not match:
                        raise ValueError("Invalid 3SEQ breakpoint interval")
                    start, end = map(int, match.groups())
                    # 3SEQ can place a boundary before the first base (position 0).
                    if not 0 <= start <= end <= len(aligned_query):
                        raise ValueError("Breakpoint outside the alignment")
                    ranges.append([coordinates[start], coordinates[end]])
                mapped.append(ranges)
            item.update(
                breakpoints_alignment=alternatives,
                breakpoints_orf1=mapped,
                p_corrected_panel=p,
                numeric_underflow=(p == 0),
            )
            records.append(item)
    return records, counts


def cases_from_run(run):
    """Use integer counts from the report to avoid rounding errors."""
    path = run / "reports/matches.tsv"
    cases = defaultdict(set)
    if path.is_file():
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if (
                    Fraction(
                        100 * int(row["identical_columns"]), int(row["max_raw_length"])
                    )
                    > SPECIES_BOUNDARY
                ):
                    cases[accession(row["accession"])].add(row["species"])
    return {
        acc: sorted(labels) for acc, labels in sorted(cases.items()) if len(labels) > 1
    }


def reference_snapshot(references):
    return tuple(row for refs in references.by_root.values() for row in refs)


def load_run_sequences(run, cases, baseline):
    result = {}

    def add(acc, seq):
        if acc in cases:
            if acc in result and result[acc] != seq:
                raise ValueError("Conflicting ORF1 records for " + acc)
            result[acc] = seq

    for species, acc, seq in baseline:
        add(acc, seq)
    paths = set(run.glob("staging/src/db_*/*/*.fasta"))
    paths.update(run.glob("reports/orf/*/ORF1_candidates.fasta"))
    for path in sorted(paths):
        for header, seq in read_fasta(path):
            add(accession(header), seq)
    missing = sorted(set(cases) - set(result))
    if missing:
        raise ValueError(
            "ORF1 records missing from both the run and the database - " + ", ".join(missing)
        )
    return result


def select_panel(query, sequence, species, baseline, comparator, excluded=()):
    panel = {}
    excluded = set(excluded) | {query}
    for label in species:
        refs = [
            (acc, seq)
            for sp, acc, seq in baseline
            if sp == label and acc not in excluded
        ]
        ranked = []
        for (acc, seq), hit in zip(
            refs, comparator.compare_many((s for _, s in refs), sequence)
        ):
            ranked.append((hit[0], acc, seq))
        used = set()
        for score, acc, seq in sorted(ranked, key=lambda r: (-r[0], r[1])):
            if seq in used:
                continue
            used.add(seq)
            panel[acc] = (label, seq, float(score))
            if len(used) == 5:
                break
        if not used:
            raise ValueError("No independent reference for " + label)
    return panel


def window_identities(alignment, query, panel, path):
    positions = [i for i, base in enumerate(alignment[query]) if base != "-"]
    rows = []
    for start in range(0, len(positions), 50):
        end = min(start + 200, len(positions))
        if end - start < 100:
            break
        indices = positions[start:end]
        for acc, (species, _, _) in panel.items():
            pairs = [(alignment[query][i], alignment[acc][i]) for i in indices]
            matches = sum(a == b and a in "ACGT" for a, b in pairs)
            callable_sites = sum(a in "ACGT" and b in "ACGT" for a, b in pairs)
            rows.append(
                (
                    query,
                    acc,
                    species,
                    start + 1,
                    end,
                    matches,
                    len(indices),
                    callable_sites,
                    "%.6f" % (100 * matches / len(indices)),
                )
            )
    write_tsv(
        path,
        [
            "query",
            "reference",
            "species",
            "orf1_start",
            "orf1_end",
            "matches_ACGT",
            "query_nt",
            "callable_sites",
            "identity_percent_query_window",
        ],
        rows,
    )


def screen_cases(cases, sequences, baseline, comparator, tools, output, keep=False):
    """Leave references, assignments and history unchanged."""
    folder = output / "recombination"
    folder.mkdir()
    metadata = dict(
        SCREEN_METHOD,
        tools=tools.versions,
        cases=len(cases),
        alpha_panel=0.05 / max(1, len(cases)),
        status="running",
    )
    save_json(folder / "method.json", metadata)
    summaries = []
    fields = [
        "accession",
        "matching_species",
        "status",
        "parent_1",
        "parent_2",
        "parent_1_species",
        "parent_2_species",
        "signal_scope",
        "minimum_recombinant_segment_nt",
        "p_corrected_panel",
        "p_adjusted_screen",
        "breakpoints_orf1",
        "references",
        "triplets_tested",
        "triplets_skipped",
        "note",
    ]
    for index, (acc, species) in enumerate(sorted(cases.items()), 1):
        print("Recombination - %d/%d, %s" % (index, len(cases), acc), flush=True)
        work = folder / acc
        work.mkdir()
        summary = dict.fromkeys(fields, "")
        summary.update(accession=acc, matching_species=";".join(species))
        try:
            panel = select_panel(
                acc, sequences[acc], species, baseline, comparator, excluded=cases
            )
            raw = {acc: sequences[acc], **{ref: data[1] for ref, data in panel.items()}}
            write_fasta(work / "ORF1.fasta", list(raw.items()))
            write_tsv(
                work / "references.tsv",
                ["accession", "species", "identity_percent"],
                [(ref, data[0], "%.8f" % data[2]) for ref, data in panel.items()],
            )
            write_fasta(
                work / "proteins.fasta",
                [(ref, prepare_sequence(seq).protein) for ref, seq in raw.items()],
            )
            command = [
                tools.mafft,
                "--amino",
                "--globalpair",
                "--maxiterate",
                "1000",
                "--thread",
                "1",
                "--inputorder",
                "--quiet",
                "proteins.fasta",
            ]
            run_command(
                command, work, work / "proteins.aligned.fasta", work / "mafft.log"
            )
            projected = project_codons(
                read_alignment(work / "proteins.aligned.fasta"), raw
            )
            write_fasta(work / "ORF1.aligned.fasta", list(projected.items()))
            write_fasta(
                work / "parents.fasta", [(ref, projected[ref]) for ref in panel]
            )
            write_fasta(work / "child.fasta", [(acc, projected[acc])])
            window_identities(projected, acc, panel, work / "windows.tsv")
            command3 = [
                tools.three_seq,
                "-f",
                "parents.fasta",
                "child.fasta",
                "-ptable",
                str(tools.ptable),
                "-id",
                "screen",
                "-t%.12g" % metadata["alpha_panel"],
                "-noprompt",
            ]
            run_command(
                command3, work, work / "3seq.console.log", work / "3seq.stderr.log"
            )
            results, counts = parse_results(
                work / "screen.3s.rec.csv", work / "screen.3s.log", acc, projected[acc]
            )
            significant = [
                r for r in results if r["p_corrected_panel"] < metadata["alpha_panel"]
            ]
            summary.update(
                status="signal_mosaique"
                if significant
                else (
                    "analyse_incomplete"
                    if counts["skipped"]
                    else "aucun_signal_detecte"
                ),
                references=len(panel),
                triplets_tested=counts["tested"],
                triplets_skipped=counts["skipped"],
            )
            if significant:
                best = min(
                    significant,
                    key=lambda r: (r["p_corrected_panel"], float(r["log10(p)"])),
                )
                p = best["p_corrected_panel"]
                summary.update(
                    parent_1=best["P_name"],
                    parent_2=best["Q_name"],
                    parent_1_species=panel[best["P_name"]][0],
                    parent_2_species=panel[best["Q_name"]][0],
                    signal_scope="intra_espece"
                    if panel[best["P_name"]][0] == panel[best["Q_name"]][0]
                    else "inter_especes",
                    minimum_recombinant_segment_nt=int(best["min_rec_length"]),
                    p_corrected_panel="sous_limite_numerique" if p == 0 else "%.8g" % p,
                    p_adjusted_screen="sous_limite_numerique"
                    if p == 0
                    else "%.8g" % min(1, p * len(cases)),
                    breakpoints_orf1=json.dumps(best["breakpoints_orf1"]),
                    note="Review the signal and possible parents. A chimeric assembly remains possible.",
                )
                if int(best["min_rec_length"]) < 100:
                    summary["note"] += "; segment minimal <100 nt"
            else:
                summary["note"] = (
                    "No automatic validation. The panel includes only detected species."
                )
            save_json(
                work / "result.json",
                {
                    "summary": summary,
                    "counts": counts,
                    "results": results,
                    "commands": [command, command3],
                },
            )
        except Exception as exc:
            summary.update(status="analyse_incomplete", note=str(exc))
            save_json(work / "error.json", summary)
        if not keep:
            with zipfile.ZipFile(
                folder / (acc + ".zip"), "w", zipfile.ZIP_DEFLATED
            ) as archive:
                for path in sorted(work.rglob("*")):
                    if path.is_file():
                        archive.write(path, path.relative_to(work))
            shutil.rmtree(work)
        summaries.append(summary)
        write_tsv(
            output / "recombination.tsv",
            fields,
            [[r[f] for f in fields] for r in summaries],
        )
    if not cases:
        write_tsv(output / "recombination.tsv", fields, [])
    metadata.update(
        status="complete",
        results={
            name: sum(r["status"] == name for r in summaries)
            for name in (
                "signal_mosaique",
                "aucun_signal_detecte",
                "analyse_incomplete",
            )
        },
    )
    save_json(folder / "method.json", metadata)
    return metadata


def screen_run(
    repo, run, output, *, threads=4, mafft="mafft", three_seq="3seq", ptable=None
):
    """Screen separately. A negative result cannot validate an assignment."""
    from .align import Comparator
    from .classify import References
    from .config import locked, source_fingerprint
    from .reference_check import check_references

    run, output = Path(run).resolve(), repo.output(output)
    info = json.loads((run / "run.json").read_text())
    if info.get("schema") != "scanellome-review-v1" or info.get("status") != "prepared":
        raise ValueError("Expected a prepared run that has not yet been applied")
    tools = ScreenTools.check(mafft, three_seq, ptable)
    with locked(repo.src, shared=True):
        if source_fingerprint(repo.src) != info["source_sha256"]:
            raise ValueError("Database changed since classification")
        output.mkdir(parents=True)
        refs = References(repo.src)
        check_references(refs, output, skip_invalid=True)
        baseline = reference_snapshot(refs)
        cases = cases_from_run(run)
        sequences = load_run_sequences(run, cases, baseline)
        comparator = Comparator(threads=threads)
        try:
            return screen_cases(cases, sequences, baseline, comparator, tools, output)
        finally:
            comparator.close()
