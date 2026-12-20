"""Genetic code 1 and exact IUPAC expansions, independent of tree and alignment tools."""

from functools import lru_cache
from itertools import product

BASES = "TCAG"
CODON_TABLE = dict(
    zip(
        ("".join(c) for c in product(BASES, repeat=3)),
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    )
)
IUPAC = dict(
    zip(
        "ACGTRYSWKMBDHVN",
        (
            "A",
            "C",
            "G",
            "T",
            "AG",
            "CT",
            "CG",
            "AT",
            "GT",
            "AC",
            "CGT",
            "AGT",
            "ACT",
            "ACG",
            "ACGT",
        ),
    )
)


@lru_cache(maxsize=3375)
def amino_options(codon):
    return frozenset(
        CODON_TABLE["".join(c)] for c in product(*(IUPAC[b] for b in codon))
    )
