from functools import lru_cache
import itertools
import re
import subprocess

from Bio import SeqIO
from Bio.Data import CodonTable, IUPACData
from Bio.Data.CodonTable import TranslationError
from Bio.Seq import Seq


class ORF1Error(ValueError):
    def __init__(self, code, message):
        self.code = code
        super().__init__(message)


def translate_orf1(seq, accession):
    """Check the coding boundaries used by the protein-guided tree alignment."""
    seq = str(seq).upper()
    if not (
        seq.startswith("ATG")
        and seq[-3:] in {"TAA", "TAG", "TGA"}
        and len(seq) % 3 == 0
    ):
        raise ORF1Error(
            "orf1_boundaries",
            f"{accession} requires ORF1 frame or boundary review "
            f"(length={len(seq)}, start={seq[:3]}, stop={seq[-3:]})",
        )
    try:
        aa = str(Seq(seq).translate(table=1, cds=True))
    except (TranslationError, ValueError) as exc:
        raise ORF1Error(
            "orf1_translation", f"{accession} requires translation review: {exc}"
        ) from exc
    if "X" in aa or "*" in aa:
        raise ORF1Error(
            "orf1_ambiguity", f"{accession} requires translation review"
        )
    return aa


@lru_cache(maxsize=4096)
def _possibilities(codon):
    table = CodonTable.unambiguous_dna_by_id[1]
    return frozenset(
        "*" if dna in table.stop_codons else table.forward_table[dna]
        for bases in itertools.product(*(IUPACData.ambiguous_dna_values[base] for base in codon))
        for dna in ("".join(bases),)
    )


def translate_preview(seq, accession):
    """Translate the supplied frame, preserving its nucleotides for projection.

    Unknown or internal-stop codons become X only in this provisional mode.
    Diagnostics use one-based positions in the original unaligned sequence.
    """
    seq = str(seq).upper()
    if not seq or not re.fullmatch("[ACGTRYSWKMBDHVN]+", seq):
        raise ORF1Error("orf1_alphabet", f"{accession} requires nonempty ungapped IUPAC DNA")
    if len(seq) % 3:
        raise ORF1Error("orf1_frame", f"{accession} length {len(seq)} is not divisible by three; no frame correction is performed")
    diagnostics = []

    def note(code, position, codon, detail, severity="warning"):
        diagnostics.append(dict(
            code=code, position=position, codon=codon,
            nt_start=position * 3 - 2, nt_end=position * 3,
            severity=severity, detail=detail,
        ))

    if seq[:3] != "ATG":
        note("noncanonical_start", 1, seq[:3], "Observed start codon translated without replacing it with methionine")
    last = len(seq) // 3
    if _possibilities(seq[-3:]) == {"*"}:
        coding = seq[:-3]
        note("terminal_stop_removed", last, seq[-3:], "Guaranteed terminal stop excluded from protein alignment and codon projection", "info")
    else:
        coding = seq
        note("missing_terminal_stop", last, seq[-3:], "Terminal codon is not a guaranteed stop; retained unchanged")
    if not coding:
        raise ORF1Error("orf1_translation", f"{accession} has no coding residues before its terminal stop")
    peptide = []
    for offset in range(0, len(coding), 3):
        codon = coding[offset:offset + 3]
        outcomes = _possibilities(codon)
        if outcomes == {"*"}:
            peptide.append("X")
            note("internal_stop_masked", offset // 3 + 1, codon, "Certain internal stop represented by X for preview alignment; original nucleotides retained")
        elif len(outcomes) != 1:
            peptide.append("X")
            note("ambiguous_codon", offset // 3 + 1, codon, "Ambiguous codon represented by X; possible translations: " + ",".join(sorted(outcomes)))
        else:
            peptide.append(next(iter(outcomes)))
    return "".join(peptide), coding, diagnostics


def translate_public(seq, accession):
    """Keep observed codons and unresolved residues, but never mask a certain stop."""
    seq = str(seq).upper()
    if len(seq) % 3:
        raise ORF1Error("orf1_frame", f"{accession} length {len(seq)} is not divisible by three")
    if seq[:3] not in {"ATG", "ACG"}:
        raise ORF1Error(
            "orf1_boundaries",
            f"{accession} has length {len(seq)} and start {seq[:3]}",
        )
    peptide, coding, notes = translate_preview(seq, accession)
    if len(coding) == len(seq):
        raise ORF1Error("orf1_boundaries", f"{accession} lacks a definite terminal stop")
    for row in notes:
        if row["code"] == "internal_stop_masked":
            raise ORF1Error(
                "orf1_translation",
                f"{accession} has an internal stop at codon {row['position']} ({row['codon']})",
            )
    return peptide, coding


def align_proteins(folder, threads, env, *, translation="strict"):
    dna = SeqIO.to_dict(SeqIO.parse(folder / "input.fa", "fasta"))
    if translation not in {"strict", "protein-x", "public"}:
        raise ValueError("Unknown protein translation policy")
    peptide, coding = {}, {}
    for key, record in dna.items():
        if translation == "public":
            peptide[key], coding[key] = translate_public(record.seq, key)
        elif translation == "protein-x":
            peptide[key], coding[key], _ = translate_preview(record.seq, key)
        else:
            peptide[key] = translate_orf1(record.seq, key)
            coding[key] = str(record.seq).upper()[:-3]
    (folder / "proteins.fa").write_text(
        "".join(f">{k}\n{v}\n" for k, v in peptide.items())
    )
    with (
        (folder / "aligned-aa.fasta").open("wb") as out,
        (folder / "align.log").open("wb") as log,
    ):
        subprocess.run(
            ["mafft", "--amino", "--thread", str(threads), "--auto", "proteins.fa"],
            cwd=folder,
            stdout=out,
            stderr=log,
            env=env,
            check=True,
        )
    proteins = SeqIO.to_dict(SeqIO.parse(folder / "aligned-aa.fasta", "fasta"))
    if set(proteins) != set(dna) or len({len(r.seq) for r in proteins.values()}) != 1:
        raise ValueError(f"Unexpected protein alignment in {folder.name}")
    with (folder / "aligned-codons.fasta").open("w") as out:
        for key, row in proteins.items():
            aa = str(row.seq).upper()
            if aa.replace("-", "") != peptide[key]:
                raise ValueError(f"Changed protein for {key}")
            nts = coding[key]
            triplets = iter(nts[i : i + 3] for i in range(0, len(nts), 3))
            mapped = "".join("---" if char == "-" else next(triplets) for char in aa)
            if mapped.replace("-", "") != nts or len(mapped) != 3 * len(aa):
                raise ValueError(f"Changed coding sequence for {key}")
            out.write(f">{key}\n{mapped}\n")
