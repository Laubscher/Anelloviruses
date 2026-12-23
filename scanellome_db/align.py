"""Direct global nucleotide identity and separate protein traces for review."""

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
    "revision": "2026-12-23-nt-direct1",
    "engine": "biopython",
    "python_package": "1.85",
    "algorithm": "Global nucleotide alignment, Needleman-Wunsch, first optimal traceback",
    "matrix": "SCANellome representative nucleotide scores (match +1, mismatch -2, IUPAC table)",
    "gap_open": -2.5,
    "gap_extend": -2.5,
    "gap_cost": "2.5 per base, including terminal gaps",
    "genetic_code": 1,
    "translation": "ORF1 validation only",
    "terminal_stop": "Included in the global nucleotide alignment",
    "identity": "100 * identical_nucleotide_columns / aligned_columns_including_gaps",
    "ambiguity": "Exact IUPAC symbol matches",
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


@lru_cache(maxsize=32768)
def _composition(sequence):
    return tuple(sequence.count(base) for base in IUPAC)


class Comparator:
    def __init__(self, cache_size=20000, threads=1):
        try:
            version = importlib.metadata.version("biopython")
        except importlib.metadata.PackageNotFoundError as exc:
            raise RuntimeError("Missing biopython package") from exc
        if version != METHOD["python_package"]:
            raise RuntimeError("Expected biopython " + METHOD["python_package"])
        if threads < 1 or cache_size < 0:
            raise ValueError("Invalid thread count or cache size")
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
        """Reproduce historical protein evidence without affecting direct identities."""
        import parasail
        if importlib.metadata.version("parasail") != "1.3.4":
            raise RuntimeError("Expected parasail 1.3.4 for historical protein traces")
        result = parasail.nw_trace_striped_16(
            first.protein, second.protein, 11, 1, parasail.blosum62
        )
        if result.saturated:
            result = parasail.nw_trace_scan_32(
                first.protein, second.protein, 11, 1, parasail.blosum62
            )
        if result.saturated:
            raise RuntimeError("Parasail saturation")
        return result

    def compare(self, reference, query, minimum=0, *, outside_group=False):
        coding_translation(reference)
        coding_translation(query)
        denominator = max(len(reference), len(query))
        if 100 * min(len(reference), len(query)) < minimum * denominator:
            with self.lock:
                self.length_skips += 1
            return None
        if reference > query:
            reference, query = query, reference
        key = (reference, query)
        with self.lock:
            if key in self.cache:
                self.cache_hits += 1
                self.cache.move_to_end(key)
                return self.cache[key]
        if outside_group and reference != query:
            # A codon-constrained bound is unsound for independent nucleotide gaps.
            upper = sum(map(min, _composition(reference), _composition(query)))
            if 100 * upper < minimum * denominator:
                with self.lock:
                    self.group_skips += 1
                return None
        if reference == query:
            matches = len(reference)
        else:
            from .nt_direct import measure
            matches, denominator = measure(reference, query)
            with self.lock:
                self.calls += 1
        if not (0 <= matches <= min(len(reference), len(query))
                and max(len(reference), len(query)) <= denominator <= len(reference) + len(query) - matches):
            raise RuntimeError("Invalid alignment counts")
        value = (Fraction(100 * matches, denominator), matches, denominator)
        with self.lock:
            self.cache[key] = value
            if len(self.cache) > self.cache_size:
                self.cache.popitem(last=False)
        return value
