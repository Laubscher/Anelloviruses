"""Protein and nucleotide views of the same review comparisons."""

from hashlib import sha256
import json
import re

from .candidate_state import review_key
from .core import records


def _digest(data):
    return sha256(data).hexdigest()


def _translate(seq):
    from .visualization.protein import _possibilities

    seq = seq.upper()
    if not re.fullmatch("[ACGTRYSWKMBDHVN]{3,}", seq):
        raise ValueError("Invalid ORF1 alphabet")
    residues = []
    for offset in range(0, len(seq) - 2, 3):
        choices = _possibilities(seq[offset:offset + 3])
        residues.append(next(iter(choices)) if len(choices) == 1 else "X")
    return "".join(residues)


def _project(query, pairs):
    """Preserve every residue, using query positions to join pairwise views."""
    widths = [0] * (len(query) + 1)
    tracks = []
    for left, right in pairs:
        if left.replace("-", "") != query or len(left) != len(right):
            raise ValueError("Alignment did not preserve the review sequence")
        gaps, values = {}, []
        for a, b in zip(left, right):
            if a == "-":
                i = len(values)
                gaps[i] = gaps.get(i, "") + b
                widths[i] = max(widths[i], len(gaps[i]))
            else:
                values.append(b)
        tracks.append((gaps, "".join(values)))
    return ["".join(gaps.get(i, "").ljust(n, "-") + seq[i:i+1] for i, n in enumerate(widths))
            for gaps, seq in [({}, query), *tracks]]


def _reference_panel(genus, raw, skip):
    panel = {}
    for header, dna in records(raw.decode("ascii")):
        key, *tokens = header.split(",")
        if not re.fullmatch("[A-Za-z0-9_.-]+", key) or key in skip or len(dna) % 3:
            continue
        tags = dict(x.split("=", 1) for x in tokens if "=" in x)
        if tags.get("GENUS") != genus:
            continue
        try:
            aa = _translate(dna)
        except ValueError:
            continue
        if "*" in aa[:-1] or not aa.strip("X*"):
            continue
        species = tags.get("SPECIES", "").removeprefix(genus + "_").removeprefix(genus + "-")
        panel[key] = (aa, species, dna)
    return panel


def _nt_statistics(query, reference):
    matches = compared = gaps = ambiguous = 0
    for a, b in zip(query, reference, strict=True):
        if a == "-" or b == "-":
            gaps += a != b
        elif a not in "ACGT" or b not in "ACGT":
            ambiguous += 1
        else:
            compared += 1
            matches += a == b
    return dict(nt_matches=matches, nt_compared=compared, nt_gaps=gaps, nt_ambiguous=ambiguous,
                nt_identity=100 * matches / compared if compared else None)


def _compare(acc, seq, panel, aligner, nt_aligner):
    aa = _translate(seq)
    if not aa.strip("X*"):
        return None
    aligner.mode = "local"
    scores = [(aligner.score(aa, ref), key) for key, (ref, _, _) in panel.items() if key != acc]
    best = sorted(scores, key=lambda t: (-t[0], t[1]))[:3]
    pairs, nt_pairs, rows = [], [], [dict(acc=acc)]
    aligner.mode = "global"
    for score, key in best:
        if score <= 0:
            continue
        ref, species, dna = panel[key]
        alignment = aligner.align(aa, ref)[0]
        pairs.append((str(alignment[0]), str(alignment[1])))
        nt = nt_aligner.align(seq, dna)[0]
        nt_pairs.append((str(nt[0]), str(nt[1])))
        rows.append(dict(acc=key, species=species, score=int(score)))
    nt_rows = _project(seq, nt_pairs)
    for i, (row, aligned) in enumerate(zip(rows, _project(aa, pairs), strict=True)):
        row.update(aligned=aligned, nt_aligned=nt_rows[i])
        if i:
            row.update(_nt_statistics(nt_rows[0], nt_rows[i]))
    return dict(rows=rows, checked=len(scores), length=len(seq), tail=seq[len(aa)*3:],
                terminal=aa.endswith("*") and len(seq) % 3 == 0)


def _species(header, genus):
    acc, *parts = header.split(",")
    tags = dict(p.split("=", 1) for p in parts if "=" in p)
    species = tags.get("SPECIES", "")
    if tags.get("GENUS") == genus and species.startswith((genus + "_", genus + "-")):
        return acc, species[len(genus) + 1:]
    return acc, ""


def _species_members(genus, files, state):
    raw = files.get("all_sequences.fasta")
    if raw is None or _digest(raw) != state.get("all_sequences_sha256"):
        return None
    members = {}
    try:
        for header, _ in records(raw.decode("ascii")):
            acc, name = _species(header, genus)
            if name:
                members.setdefault(name, set()).add(acc)
    except ValueError:
        return None
    return members


def comparisons(genus, bundle, pending):
    """Only verified, stored ORF1 observations are translated, in their supplied frame."""
    if not pending:
        return {}
    files, state = bundle["files"], bundle["state"]
    refs = files.get("representatives.fasta")
    if (not refs or state.get("genus") != genus or _digest(refs) != state.get("representatives_sha256")
            or _digest(files["review.json"]) != state.get("review_sha256")):
        return {}
    review = json.loads(files["review.json"])
    if review.get("genus") != genus:
        return {}
    skip = set(review.get("withdrawn", {}))
    skip.update(r["accession"] for r in review["records"].values() if r["status"] == "open")
    try:
        from Bio.Align import PairwiseAligner, substitution_matrices
        aligner = PairwiseAligner(substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                  open_gap_score=-10, extend_gap_score=-1)
        nt_aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("NUC.4.4"),
                                     open_gap_score=-10, extend_gap_score=-1)
        panel = _reference_panel(genus, refs, skip)
    except (ImportError, ValueError, OSError):
        return {}
    result = {}
    members = _species_members(genus, files, state)
    for key, row in pending:
        try:
            acc = row["accession"]
            digest = row["sequence_sha256"]
            name = f"sequences/{digest}.fasta"
            data = files[name]
            monitored = (row.get("status") == "validated" and acc not in review.get("withdrawn", {})
                         and review.get("monitored", {}).get(acc, {}).get("review_id") == key)
            if (not re.fullmatch("[A-Za-z0-9_.-]+", acc) or (row.get("status") != "open" and not monitored)
                    or "orf1" not in row.get("kinds", []) or row["sequence_file"] != name
                    or _digest(data) != row["file_sha256"]):
                continue
            (header, seq), = records(data.decode("ascii"))
            if header != digest or _digest(seq.encode()) != digest or review_key(acc, seq) != key:
                continue
            view = _compare(acc, seq, panel, aligner, nt_aligner)
            if view:
                names = {s for h in row.get("headers", []) if isinstance(h, str)
                         for a, s in [_species(h, genus)] if a == acc and s}
                if len(names) == 1 and members is not None:
                    name = names.pop()
                    view.update(species=name, peer_count=len(members.get(name, set()) - {acc}))
                result[key] = view
        except (ValueError, IndexError, KeyError, TypeError, OverflowError):
            continue
    return result
