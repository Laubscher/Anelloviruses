"""Global protein alignment in C and nucleotide identity over aligned codons."""

from collections import OrderedDict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import importlib.metadata
from threading import Lock
from .codons import CODON_TABLE, IUPAC, amino_options
from .core import GROUP_MIN, SPECIES_BOUNDARY, InvalidORF1

METHOD = {
    "revision": "2026-10-21-protein1",
    "engine": "parasail",
    "python_package": "1.3.4",
    "algorithm": "Global protein alignment, nw_trace_striped_16 with scan_32 on saturation",
    "matrix": "BLOSUM62",
    "gap_open": 11,
    "gap_extend": 1,
    "gap_cost": "11 + (length - 1), including terminal gaps",
    "genetic_code": 1,
    "translation": "Literal codons, ATG=M and ACG=T, no frameshift correction",
    "terminal_stop": "Removed before translation and included in nucleotide identity",
    "identity": "100 * identical_nucleotide_columns / max_raw_nucleotide_length",
    "ambiguity": "Unresolved residues use X. Nucleotide identity uses exact IUPAC symbol matches.",
    "species_threshold": f">{SPECIES_BOUNDARY}",
    "group_threshold": f">={GROUP_MIN}",
    "pair_order": "Lexicographic on nucleotide strings",
}

@dataclass(frozen=True)
class Translation:
    protein: str
    nucleotides: object
    ambiguous_codons: int
    possible_stops: int


@lru_cache(maxsize=32768)
def coding_translation(sequence):
    """Pure Python checks also used by the review site without NumPy."""
    if not sequence or set(sequence) - IUPAC.keys():
        raise ValueError("Empty sequence or invalid IUPAC nucleotide")
    if len(sequence) % 3:
        raise InvalidORF1("Length not divisible by 3 (%d nt)" % len(sequence))
    if len(sequence) < 6:
        raise InvalidORF1("Empty protein")
    if amino_options(sequence[-3:]) != {"*"}:
        raise InvalidORF1("Missing terminal stop - " + sequence[-3:])
    protein, ambiguous, possible_stops = [], 0, 0
    for offset in range(0, len(sequence) - 3, 3):
        codon = sequence[offset : offset + 3]
        options = amino_options(codon)
        if options == {"*"}:
            raise InvalidORF1(
                "Internal stop at codon %d (%s)" % (offset // 3 + 1, codon)
            )
        protein.append(next(iter(options)) if len(options) == 1 else "X")
        ambiguous += int(codon not in CODON_TABLE)
        possible_stops += int("*" in options)
    return "".join(protein), ambiguous, possible_stops


@lru_cache(maxsize=32768)
def prepare_sequence(sequence):
    """Keep all bases unchanged. ORF detection rules live in core.py."""
    import numpy as np

    protein, ambiguous, possible_stops = coding_translation(sequence)
    return Translation(
        protein,
        np.frombuffer(sequence.encode("ascii"), dtype=np.uint8),
        ambiguous,
        possible_stops,
    )


def projected_matches(result, first, second):
    """Count aligned matches directly from the CIGAR string."""
    import numpy as np

    cigar = result.cigar
    if cigar.beg_query != 0 or cigar.beg_ref != 0:
        raise RuntimeError("Unexpected global alignment offset")
    i = j = matches = block = 0
    for encoded in cigar.seq.tolist():
        length, operation = encoded >> 4, encoded & 15
        if length <= 0:
            raise RuntimeError("Empty CIGAR operation")
        if operation in (0, 7, 8):
            block += 3 * length
            continue
        if block:
            matches += int(
                np.count_nonzero(
                    first.nucleotides[i : i + block]
                    == second.nucleotides[j : j + block]
                )
            )
            i += block
            j += block
            block = 0
        if operation == 1:
            i += 3 * length
        elif operation == 2:
            j += 3 * length
        else:
            raise RuntimeError("Invalid global CIGAR operation %d" % operation)
    if block:
        matches += int(
            np.count_nonzero(
                first.nucleotides[i : i + block] == second.nucleotides[j : j + block]
            )
        )
        i += block
        j += block
    if i != 3 * len(first.protein) or j != 3 * len(second.protein):
        raise RuntimeError("Incomplete protein projection")
    matches += int(np.count_nonzero(first.nucleotides[-3:] == second.nucleotides[-3:]))
    return matches


class Comparator:
    def __init__(self, cache_size=20000, threads=1):
        try:
            import parasail
        except ImportError as exc:
            raise RuntimeError("Missing parasail package") from exc
        if importlib.metadata.version("parasail") != METHOD["python_package"]:
            raise RuntimeError("Expected parasail " + METHOD["python_package"])
        if threads < 1 or cache_size < 0:
            raise ValueError("Invalid thread count or cache size")
        self.parasail, self.matrix = parasail, parasail.blosum62
        self.cache = OrderedDict()
        self.cache_size = cache_size
        self.calls = self.cache_hits = self.length_skips = self.group_skips = 0
        self.lock = Lock()
        self.pool = ThreadPoolExecutor(max_workers=threads) if threads > 1 else None

    def close(self):
        if self.pool is not None:
            self.pool.shutdown(wait=True)

    def compare_many(self, references, query, minimum=0):
        def pair(reference):
            return self.compare(reference, query, minimum)

        return self.pool.map(pair, references) if self.pool else map(pair, references)

    def compare_other_groups(self, references, query, minimum):
        """Use the optional rejection bound only in guided out-of-group searches."""
        def pair(reference):
            return self.compare(reference, query, minimum, outside_group=True)

        return self.pool.map(pair, references) if self.pool else map(pair, references)

    def protein_trace(self, first, second):
        result = self.parasail.nw_trace_striped_16(
            first.protein, second.protein, 11, 1, self.matrix
        )
        if result.saturated:
            result = self.parasail.nw_trace_scan_32(
                first.protein, second.protein, 11, 1, self.matrix
            )
        if result.saturated:
            raise RuntimeError("Parasail saturation")
        return result

    def compare(self, reference, query, minimum=0, *, outside_group=False):
        first, second = prepare_sequence(reference), prepare_sequence(query)
        denominator = max(len(reference), len(query))
        if 100 * min(len(reference), len(query)) < minimum * denominator:
            with self.lock:
                self.length_skips += 1
            return None
        if reference > query:
            reference, query, first, second = query, reference, second, first
        key = (reference, query)
        with self.lock:
            if key in self.cache:
                self.cache_hits += 1
                self.cache.move_to_end(key)
                return self.cache[key]
        if outside_group and reference != query:
            from .group_bound import can_skip
            if can_skip(reference, query, minimum):
                with self.lock:
                    self.group_skips += 1
                return None
        if reference == query:
            matches = len(reference)
        else:
            result = self.protein_trace(first, second)
            matches = projected_matches(result, first, second)
            with self.lock:
                self.calls += 1
        if not 0 <= matches <= min(len(reference), len(query)):
            raise RuntimeError("Invalid match count")
        value = (Fraction(100 * matches, denominator), matches, denominator)
        with self.lock:
            self.cache[key] = value
            if len(self.cache) > self.cache_size:
                self.cache.popitem(last=False)
        return value
