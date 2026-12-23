"""Conservative pruning for a search across candidate groups.

Any projection made by align.projected_matches is a path through a codon
alignment. Maximizing nucleotide matches over *all* such paths with zero
gap costs can only increase that count. The separately compared terminal
stops contribute exactly their original matches. This is never an identity
measurement and must not be stored as one.
"""

from functools import lru_cache
from string import ascii_letters, digits

from .align import METHOD
from .codons import CODON_TABLE


_ALPHABET = ascii_letters + digits + "+/"
_SYMBOLS = dict(zip(CODON_TABLE, _ALPHABET, strict=True))
_SENSE = {codon: symbol for codon, symbol in _SYMBOLS.items() if CODON_TABLE[codon] != "*"}
_MAX_NT = 32_000  # Leave headroom below signed 16-bit saturation.


def _matches(a, b):
    return sum(x == y for x, y in zip(a, b))


@lru_cache(maxsize=1)
def _engine():
    import parasail

    if parasail.__version__ != "1.3.4":
        return None
    matrix = parasail.matrix_create(_ALPHABET, 3, 0, case_sensitive=True)
    mapper = matrix.mapper
    if matrix.size != 65 or any(mapper[ord(c)] != i for i, c in enumerate(_ALPHABET)):
        return None
    values = matrix.matrix
    for i, a in enumerate(CODON_TABLE):
        for j, b in enumerate(CODON_TABLE):
            score = _matches(a, b)
            matrix.set_value(i, j, score)
            if values[i, j] != score:
                return None
    if (matrix.min, matrix.max) != (0, 3):
        return None
    return parasail, matrix


@lru_cache(maxsize=8192)
def _encode(sequence):
    if not 6 <= len(sequence) <= _MAX_NT or len(sequence) % 3 or CODON_TABLE.get(sequence[-3:]) != "*":
        return None
    try:
        return "".join(_SENSE[sequence[i:i + 3]] for i in range(0, len(sequence) - 3, 3))
    except KeyError:  # Ambiguous nucleotide, internal stop or invalid symbol.
        return None


def _upper_matches(reference, query):
    a, b = _encode(reference), _encode(query)
    if not a or not b:
        return None
    engine = _engine()
    if engine is None:
        return None
    parasail, matrix = engine
    result = parasail.nw_scan_16(a, b, 0, 0, matrix)
    if result.saturated or not 0 <= result.score <= 3 * min(len(a), len(b)):
        return None
    return result.score + _matches(reference[-3:], query[-3:])


def can_skip(reference: str, query: str, minimum: int) -> bool:
    """Return True only if the usual comparison cannot reach the inclusive cutoff."""
    if (type(minimum) is not int or not 0 < minimum <= 100
            or not isinstance(reference, str) or not isinstance(query, str)
            or METHOD.get("revision") != "2026-10-21-protein1"):
        return False
    try:
        upper = _upper_matches(reference, query)
    except Exception:
        # This optional accelerator must never replace a failed bound with a rejection.
        return False
    return upper is not None and 100 * upper < minimum * max(len(reference), len(query))
