"""Check reference translations without changing historical FASTA files."""

from collections import Counter
from hashlib import sha256
from .align import prepare_sequence
from .core import write_tsv
from .registry import SHORT_ORF1_SOURCE, history_path, parse


def reference_minimum(src):
    """Honor a 1500-nt admission only while the registered ORF1 is unchanged."""
    approved = None

    def minimum(key, sequence):
        nonlocal approved
        if len(sequence) >= 1800:
            return 1800
        if approved is None:
            path = history_path(src)
            entries = parse(path.read_bytes()) if path.name == "accessions.tsv" else {}
            approved = {k: entry.source.removeprefix(SHORT_ORF1_SOURCE) for k, entry in entries.items()
                        if entry.status == "integrated" and entry.source.startswith(SHORT_ORF1_SOURCE)}
        if key in approved and sha256(sequence.encode()).hexdigest() == approved[key]:
            return 1500
        return 1800

    return minimum


def check_references(references, output, skip_invalid=False, *, allow_empty=False):
    rows, invalid, counts = [], [], Counter()
    minimum = reference_minimum(references.src)
    collections = [
        ("species", root, records) for root, records in references.by_root.items()
    ]
    collections += [
        ("group", root, records)
        for groups in references.groups.values()
        for root, records in groups.items()
    ]
    replacements = []
    empty = []
    for kind, root, records in collections:
        retained = []
        for label, acc, sequence in records:
            counts[kind + "_total"] += 1
            messages = []
            try:
                translated = prepare_sequence(sequence)
            except ValueError as exc:
                state = "excluded" if skip_invalid else "blocking"
                messages.append(str(exc))
                invalid.append(acc)
                counts[kind + "_invalid"] += 1
            else:
                retained.append((label, acc, sequence))
                state = "warning"
                cutoff = minimum(acc, sequence)
                if len(sequence) < cutoff:
                    messages.append(f"Reference shorter than {cutoff} nt")
                if sequence[:3] not in {"ATG", "ACG"}:
                    messages.append("Nonstandard start %s" % sequence[:3])
                if set(sequence) - set("ACGT"):
                    messages.append(
                        "Ambiguous codons %d, possible internal stops %d, terminal codon %s"
                        % (
                            translated.ambiguous_codons,
                            translated.possible_stops,
                            sequence[-3:],
                        )
                    )
            if messages:
                path = references.reference_paths[(kind, root, label, acc)]
                rows.append(
                    (
                        kind,
                        root,
                        label,
                        acc,
                        str(path.relative_to(references.src)),
                        len(sequence),
                        state,
                        "; ".join(messages),
                    )
                )
        if kind == "species":
            lost = {r[0] for r in records} - {r[0] for r in retained}
            empty.extend(sorted(lost))
        elif records and not retained:
            empty.append("group " + root)
        replacements.append((records, retained))
    report = output / "reference_review.tsv"
    write_tsv(
        report,
        [
            "role",
            "database",
            "label",
            "accession",
            "path",
            "length_nt",
            "status",
            "reason",
        ],
        rows,
    )
    if invalid and not skip_invalid:
        raise ValueError(f"{len(invalid)} invalid references - {report.name}")
    if empty and not allow_empty:
        raise ValueError("No valid reference for " + ", ".join(empty))
    if allow_empty:
        write_tsv(
            output / "reference_unavailable.tsv",
            ["kind", "label", "reason"],
            [("group", label[6:], "no_translatable_reference")
             if label.startswith("group ") else
             ("species", label, "no_translatable_reference")
             for label in sorted(set(empty))],
        )
    if skip_invalid:
        for records, retained in replacements:
            records[:] = retained
    print(
        f"References - excluded={len(invalid)} warnings={len(rows) - len(invalid)}",
        flush=True,
    )
    return {
        **dict(counts),
        "excluded_accessions": sorted(set(invalid)) if skip_invalid else [],
        "warnings": len(rows) - len(invalid),
        **({"unavailable_labels": sorted(set(empty))} if allow_empty else {}),
    }
