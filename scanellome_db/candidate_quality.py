"""Apply the existing terminal QC rules to newly proposed assignments only."""

from dataclasses import dataclass
from statistics import median

from .align import prepare_sequence
from .core import InvalidORF1, write_tsv
from . import terminal_qc


PASSING = {"no_signal", "insufficient_peers"}
COLUMNS = [
    "accession", "species", "nt", "status", "support", "comparisons",
    "indel_position_and_delta_nt", "median_unaligned_aa", "median_end_offset_aa",
    "peers", "note",
]


@dataclass(frozen=True)
class QualityDecision:
    status: str
    support: int = 0
    pairs: tuple = ()
    event: str = ""
    note: str = ""

    @property
    def accepted(self):
        return self.status in PASSING


def exclude_references(references, accessions):
    """Remove explicit holds from the in-memory reference view, never its files."""
    excluded = set(accessions)
    observed = set()
    buckets = [references.by_root]
    buckets.extend(references.groups.values())
    for bucket in buckets:
        for root, entries in bucket.items():
            observed.update(acc for _, acc, _ in entries if acc in excluded)
            bucket[root] = [row for row in entries if row[1] not in excluded]
    return observed


class CandidateQualityGate:
    """Screen one new query against the current eligible same-species records."""

    def __init__(self, references, excluded=()):
        try:
            import parasail
        except ImportError as exc:
            raise RuntimeError("Candidate QC requires parasail") from exc
        self.references = references
        self.excluded = set(excluded)
        self.lib = parasail
        self.matrix = parasail.matrix_create("ACGTN", 2, -2)
        self.translations = {}
        self.rows = {}
        self.details = {}

    def _translation(self, accession, sequence):
        cached = self.translations.get(accession)
        if cached is None or cached[0] != sequence:
            try:
                result = prepare_sequence(sequence)
            except (InvalidORF1, ValueError):
                result = None
            cached = self.translations[accession] = (sequence, result)
        return cached[1]

    def evaluate(self, accession, sequence, species):
        """Hold a bad query without demoting any existing reference or stopping peers."""
        try:
            query = prepare_sequence(sequence)
        except (InvalidORF1, ValueError) as exc:
            decision = QualityDecision("invalid_orf", note=str(exc))
            self._remember(accession, sequence, species, decision)
            return decision
        dna, protein = {accession: sequence}, {accession: query.protein}
        peers = []
        for entries in self.references.by_root.values():
            for taxon, acc, seq in entries:
                if taxon != species or acc == accession or acc in self.excluded:
                    continue
                translated = self._translation(acc, seq)
                if translated is None or translated.possible_stops:
                    continue
                peers.append(acc)
                dna[acc], protein[acc] = seq, translated.protein
        try:
            _, selected = next(terminal_qc._neighbors([accession], peers, dna))
            pairs = tuple(
                pair for ref in selected
                if (pair := terminal_qc._compare(
                    accession, ref, dna, protein, self.lib, self.matrix
                )) is not None
            )
            status, support, event = terminal_qc.classify(pairs)
            decision = QualityDecision(status, support, pairs, event)
        except (InvalidORF1, ValueError) as exc:
            # Sequence-specific failures are review items. Missing dependencies,
            # operating-system errors and exhausted resources still fail the run.
            decision = QualityDecision("comparison_error", note=str(exc))
        self._remember(accession, sequence, species, decision)
        return decision

    def _remember(self, accession, sequence, species, decision):
        pairs = decision.pairs
        self.rows[accession] = [
            accession, species, len(sequence), decision.status, decision.support,
            len(pairs), decision.event,
            median(p.tail for p in pairs) if pairs else "",
            median(p.tail - p.peer_tail for p in pairs) if pairs else "",
            ",".join(p.peer for p in pairs), decision.note,
        ]
        self.details[accession] = [
            [accession, p.peer, p.start_offset, p.tail, p.peer_tail,
             ",".join(f"{pos}:{size:+d}" for pos, size in p.events)]
            for p in pairs
        ]

    def write(self, folder):
        write_tsv(folder / "candidate_qc.tsv", COLUMNS,
                  [self.rows[key] for key in sorted(self.rows)])
        write_tsv(
            folder / "candidate_qc_pairs.tsv",
            ["accession", "reference", "start_offset_aa", "unaligned_aa",
             "reference_unaligned_aa", "indels_position_and_delta_nt"],
            [row for key in sorted(self.details) for row in self.details[key]],
        )
