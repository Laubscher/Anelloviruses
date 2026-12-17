import subprocess

from Bio import SeqIO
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


def align_proteins(folder, threads, env):
    dna = SeqIO.to_dict(SeqIO.parse(folder / "input.fa", "fasta"))
    peptide = {}
    for key, record in dna.items():
        peptide[key] = translate_orf1(record.seq, key)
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
            nts = str(dna[key].seq).upper()[:-3]
            triplets = iter(nts[i : i + 3] for i in range(0, len(nts), 3))
            mapped = "".join("---" if char == "-" else next(triplets) for char in aa)
            if mapped.replace("-", "") != nts or len(mapped) != 3 * len(aa):
                raise ValueError(f"Changed coding sequence for {key}")
            out.write(f">{key}\n{mapped}\n")
