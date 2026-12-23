"""Global nucleotide identities with the representative scoring matrix."""
from threading import local

from .representatives import make_aligner, identity

try:
    from ._nt_fast import counts
except ImportError:  # Portable fallback for a source checkout or a missing compiler.
    counts = None

_local = local()


def measure(a, b):
    """Return exact matches and aligned columns in deterministic sequence order."""
    if a > b:
        a, b = b, a
    if not a:
        raise ValueError("Empty nucleotide sequence")
    if a == b:
        return len(a), len(a)
    if counts is not None:
        result = counts(a, b)
        if result is not None:
            return result
    if not hasattr(_local, "aligner"):
        _local.aligner = make_aligner()
    alignment = _local.aligner.align(a, b)[0]
    columns = int(alignment.length)
    return round(identity(alignment) * columns), columns
