"""Read-only evidence for a published Unclassified record, after draft token creation."""

from .align import METHOD, Comparator, prepare_sequence
from .config import GENERA
from .core import accession, records
from .mirror_catalog import exemplars
from .registry import PENDING_TAXONOMY, parse


def _codons(sequence, alignment):
    codons = iter(sequence[i:i+3] for i in range(0, len(sequence)-3, 3))
    return "".join("---" if aa == "-" else next(codons) for aa in alignment) + sequence[-3:]


def aligned_pair(comparator, query, reference, evidence):
    """Recreate the recorded method, including untagged legacy projections."""
    method = evidence.get("identity_method", "2026-10-21-protein1")
    if method not in ("2026-10-21-protein1", METHOD["revision"]):
        return None
    first, second = (prepare_sequence(s) for s in sorted((query, reference)))
    result = comparator.protein_trace(first, second)
    trace = result.traceback
    left, right = trace.query, trace.ref
    if query > reference:
        left, right = right, left
    if (left.replace("-", "") != prepare_sequence(query).protein or
            right.replace("-", "") != prepare_sequence(reference).protein):
        return None
    if method == "2026-10-21-protein1":
        q, r = _codons(query, left), _codons(reference, right)
        length = max(len(query), len(reference))
    else:
        from .representatives import make_aligner

        aligned = make_aligner().align(*sorted((query, reference)))[0]
        q, r = aligned[0], aligned[1]
        if query > reference:
            q, r = r, q
        length = len(q)
    matches = sum(a == b != "-" for a, b in zip(q, r, strict=True))
    if (matches != evidence.get("matches") or length != evidence.get("denominator")
            or round(100 * matches / length, 2) != evidence.get("identity")):
        return None
    return dict(nt=[q, r], aa=[left, right])


def annotate(rows, read):
    labels = exemplars()
    targets = {}
    for row in rows:
        comparisons = [dict(v) for v in row.get("identities", ())]
        for v in comparisons:
            key = v.get("reference")
            genus, species = labels.get(key, ("", ""))
            if genus and genus == v.get("genus"):
                v["species"] = species
                if genus in GENERA.values() and row.get("current", {}).get("status") != "excluded":
                    targets.setdefault(genus, set()).add(key)
        if comparisons:
            row["identities"] = comparisons
    if not targets:
        return
    raw = read("src/accessions.tsv")
    if not raw:
        return
    registry = parse(raw)
    refs = {}
    for genus, keys in targets.items():
        data = read("candidates/" + genus + "/all_sequences.fasta") or b""
        for header, seq in records(data.decode()):
            key = accession(header)
            if key not in keys:
                continue
            entry = registry.get(key)
            if (entry and entry.in_database and entry.status == "integrated"
                    and PENDING_TAXONOMY not in entry.reason.split("|")):
                refs[key] = seq if key not in refs else None
    if not refs:
        return
    try:
        comparator = Comparator()
    except RuntimeError:
        return
    for row in rows:
        if row.get("current", {}).get("status") == "excluded":
            continue
        for v in row.get("identities", ()):
            ref = refs.get(v.get("reference"))
            if not ref or not v.get("species"):
                continue
            try:
                pair = aligned_pair(comparator, row["nt"], ref, v)
            except (ImportError, ValueError, RuntimeError):
                continue
            if pair:
                v["alignment"] = pair
