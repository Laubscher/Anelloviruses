"""Single-writer, sparse identity matrix for offline comparisons.

Use `with IdentityMatrix(path) as matrix`. A clean exit commits measured pairs.
The direct nucleotide comparator is the only source of scores. The matrix
contains neither accessions nor assignments and never reuses a length skip.
"""

from fractions import Fraction
from hashlib import sha256
import json
import sqlite3

from .. import align


def _digest(sequence):
    return sha256(sequence.encode("ascii")).digest()


class IdentityMatrix:
    """Cache exact match counts by method and unordered pair of sequence hashes."""

    def __init__(self, path):
        self.path = path
        self.hits = self.misses = self.skips = 0

    def __enter__(self):
        self._settings = align.METHOD.copy()
        method = json.dumps(self._settings, sort_keys=True, separators=(",", ":"))
        self._method = sha256(method.encode()).digest()
        self._comparator = align.Comparator(cache_size=0)
        self._db = sqlite3.connect(self.path)
        try:
            self._db.execute("""
                CREATE TABLE IF NOT EXISTS identity_v1 (
                    method BLOB NOT NULL, lo BLOB NOT NULL, hi BLOB NOT NULL,
                    matches INTEGER NOT NULL, denominator INTEGER NOT NULL,
                    PRIMARY KEY (method, lo, hi)
                ) WITHOUT ROWID
            """)
        except Exception:
            self._db.close()
            self._comparator.close()
            raise
        return self

    def __exit__(self, exc_type, exc, traceback):
        try:
            if exc_type is None:
                self._db.commit()
            else:
                self._db.rollback()
        finally:
            self._db.close()
            self._comparator.close()

    def checkpoint(self):
        """Keep finished comparisons when a long offline job is interrupted."""
        if self._settings != align.METHOD:
            raise RuntimeError("Alignment method changed. Reopen the identity matrix.")
        self._db.commit()

    def compare(self, reference, query, minimum=0):
        if self._settings != align.METHOD:
            raise RuntimeError("Alignment method changed. Reopen the identity matrix.")
        shortest, longest = sorted((len(reference), len(query)))
        # This test precedes cache lookup in align.Comparator as well. Delegate
        # skips to preserve its ORF validation, even when a score already exists.
        if 100 * shortest < minimum * longest:
            result = self._comparator.compare(reference, query, minimum)
            self.skips += 1
            return result

        key = (self._method, *sorted((_digest(reference), _digest(query))))
        row = self._db.execute(
            "SELECT matches, denominator FROM identity_v1 WHERE method=? AND lo=? AND hi=?",
            key,
        ).fetchone()
        if row is not None:
            matches, denominator = row
            if (type(matches) is not int or not 0 <= matches <= shortest
                    or type(denominator) is not int or not longest <= denominator <= shortest + longest - matches):
                raise ValueError("Invalid cached identity counts")
            self.hits += 1
            return Fraction(100 * matches, denominator), matches, denominator

        result = self._comparator.compare(reference, query, minimum)
        if result is None:
            self.skips += 1
            return None
        score, matches, denominator = result
        if not longest <= denominator <= shortest + longest - matches or score != Fraction(100 * matches, denominator):
            raise ValueError("Comparator no longer matches the matrix format")
        self._db.execute(
            "INSERT INTO identity_v1 VALUES (?, ?, ?, ?, ?)", (*key, matches, denominator)
        )
        self.misses += 1
        return result

    def compare_many(self, references, query, minimum=0):
        return (self.compare(ref, query, minimum) for ref in references)
