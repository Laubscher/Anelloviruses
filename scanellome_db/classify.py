"""Group prediction, species assignment and rechecks of no_sp records."""

from collections import defaultdict
import time
from .core import GROUP_MIN, SPECIES_BOUNDARY, accession, read_fasta, classification_decision
from .config import GENERA, GROUPS, UNCLASSIFIED, genus_directories


def group_references(src, genus):
    """Read group aliases with the same database mapping for QC and classification."""
    folder = src / ("db_Group-" + GROUPS[genus])
    if folder.is_symlink():
        raise ValueError("Symlinked reference - " + str(folder))
    for path in sorted(folder.glob("*/*.fasta")):
        if path.is_symlink() or path.parent.is_symlink():
            raise ValueError("Symlinked reference - " + str(path))
        label = path.parent.name
        group = label.rsplit("-", 1)[-1]
        # Beta-B2 maps to the 2025 NA folder.
        suffix = "NA" if genus == GENERA["beta"] and group == "B2" else group
        for header, sequence in read_fasta(path):
            yield "db_" + genus + "-" + suffix, label, accession(header), sequence, path


class References:
    def __init__(self, src, genera=None):
        self.src = src
        self.genera = list(genera or GENERA.values())
        self.roots, self.by_root, self.species_path, self.species_genus = {}, {}, {}, {}
        self.groups = {}
        self.reference_paths = {}
        from .registry import PENDING_TAXONOMY, history_path, parse

        # Publication and taxonomic reference eligibility are independent.
        history = history_path(src)
        pending = set()
        if history.name == "accessions.tsv":
            pending = {acc for acc, row in parse(history.read_bytes()).items()
                       if PENDING_TAXONOMY in row.reason.split("|")}
        seen = {}
        for genus in self.genera:
            roots = genus_directories(src, genus)
            self.roots[genus] = [r.name for r in roots]
            for root in roots:
                refs = self.by_root[root.name] = []
                for path in sorted(root.glob("*/*.fasta")):
                    species = path.parent.name
                    if path.is_symlink() or path.parent.is_symlink():
                        raise ValueError("Symlinked reference - " + str(path))
                    if (
                        species in self.species_path
                        and self.species_path[species] != path.parent
                    ):
                        raise ValueError("Duplicate species folder - " + species)
                    self.species_path[species], self.species_genus[species] = (
                        path.parent,
                        genus,
                    )
                    rows = read_fasta(path)
                    if len(rows) != 1:
                        raise ValueError("Expected one record in " + str(path))
                    header, sequence = rows[0]
                    acc = accession(header)
                    if acc in seen:
                        raise ValueError("Duplicate accession - " + acc)
                    seen[acc] = path
                    if acc in pending:
                        continue
                    self.reference_paths[("species", root.name, species, acc)] = path
                    refs.append((species, acc, sequence))
            if not any(self.by_root[r] for r in self.roots[genus]):
                raise ValueError("Missing references for " + genus)
            if genus in GROUPS:
                group_path = src / ("db_Group-" + GROUPS[genus])
                refs = self.groups[genus] = defaultdict(list)
                for root, label, acc, sequence, path in group_references(src, genus):
                    if acc in pending:
                        continue
                    if root not in self.roots[genus]:
                        raise ValueError("Missing group database - " + label + " -> " + root)
                    self.reference_paths[("group", root, label, acc)] = path
                    refs[root].append((label, acc, sequence))
                if not refs:
                    raise ValueError("Missing group references - " + str(group_path))

    def add(self, species, acc, sequence):
        root = self.species_path[species].parent.name
        self.by_root[root].append((species, acc, sequence))


def better(hits, species, hit):
    old = hits.get(species)
    if old is None or hit[0] > old[0] or (hit[0] == old[0] and hit[1] < old[1]):
        hits[species] = hit


class Classifier:
    def __init__(self, references, comparator, statuses):
        self.refs, self.comparator, self.statuses = references, comparator, statuses
        self.queries = {}
        self.group_cache = {}
        self.scan_cache = {}
        self.exhaustive_groups = False
        self.group_guide = None
        self.expanded_groups = defaultdict(set)
        self.expanded_genera = set()
        self.last_progress = time.monotonic()

    def _query(self, acc, sequence):
        # Only append-only reference growth can reuse earlier pair scores.
        if acc in self.queries and self.queries[acc] != sequence:
            self.forget(acc)
        self.queries[acc] = sequence

    def preclassify(self, acc, sequence, genus):
        self._query(acc, sequence)
        groups = self.group_cache.setdefault(acc, {})
        if genus not in groups:
            found = {}
            for root, refs in self.refs.groups.get(genus, {}).items():
                best = {}
                results = self.comparator.compare_many(
                    (r[2] for r in refs), sequence, minimum=GROUP_MIN
                )
                for (label, ref_acc, reference), result in zip(refs, results):
                    if result is not None:
                        score, matches, denominator = result
                        better(best, root, (score, ref_acc, matches, denominator))
                if root in best and best[root][0] >= GROUP_MIN:
                    found[root] = best[root]
            groups[genus] = found
        return groups[genus]

    def scan(self, acc, sequence, roots, *, predicted=None):
        self._query(acc, sequence)
        scans = self.scan_cache.setdefault(acc, {})
        hits = {}
        for root in roots:
            processed, previous = scans.get(root, (0, {}))
            refs = self.refs.by_root[root]
            new_refs = refs[processed:]
            compare = self.comparator.compare_many
            if predicted and root != predicted and not root.endswith("-NA"):
                compare = getattr(self.comparator, "compare_other_groups", compare)
            results = compare(
                (r[2] for r in new_refs), sequence, minimum=SPECIES_BOUNDARY
            )
            for (species, ref_acc, reference), result in zip(new_refs, results):
                if result is not None and result[0] >= SPECIES_BOUNDARY:
                    score, matches, denominator = result
                    better(previous, species, (score, ref_acc, matches, denominator))
                if time.monotonic() - self.last_progress >= 30:
                    print(f"{acc} - {root}", flush=True)
                    self.last_progress = time.monotonic()
            scans[root] = (len(refs), previous)
            for species, hit in previous.items():
                better(hits, species, hit)
        return hits

    def within_genus(self, acc, sequence, genus):
        groups = self.preclassify(acc, sequence, genus)
        roots = self.refs.roots[genus]
        order = list(roots)
        guided = None
        if self.group_guide is not None and genus in self.refs.groups:
            order = self.group_guide.order(genus, acc, sequence, roots, order)
            guided = self.group_guide.predicted(genus, acc)
        # Only an unambiguous sequence prediction can narrow the initial search.
        # A guide can order an unresolved search but cannot resolve it on its own.
        predicted = next(iter(groups)) if len(groups) == 1 else None
        if predicted and (predicted.endswith("-NA") or guided and guided != predicted):
            predicted = None
        if predicted and not self.exhaustive_groups:
            first = [predicted] + [r for r in roots if r.endswith("-NA")]
        else:
            first = order
        hits = self.scan(acc, sequence, first, predicted=predicted)
        stages = [genus + (":predicted_group" if predicted and not self.exhaustive_groups else ":all_groups")]
        qualifying = [h[1] for h in hits.values() if h[0] > SPECIES_BOUNDARY]
        if len(first) < len(roots) and (
            len(qualifying) != 1 or
            not any(r[1] == qualifying[0] for r in self.refs.by_root[predicted])
        ):
            self.expanded_groups[acc].add(genus)
        if genus in self.expanded_groups.get(acc, ()):
            for species, hit in self.scan(
                acc, sequence, [r for r in order if r not in first], predicted=predicted
            ).items():
                better(hits, species, hit)
            stages.append(genus + ":other_groups")
        return hits, stages

    def decide(self, acc, sequence, source_genus):
        hits, stages = {}, []
        if source_genus != UNCLASSIFIED:
            hits, stages = self.within_genus(acc, sequence, source_genus)
        if not any(h[0] > SPECIES_BOUNDARY for h in hits.values()):
            self.expanded_genera.add(acc)
        if acc in self.expanded_genera:
            for genus in self.refs.genera:
                if genus == source_genus:
                    continue
                more, path = self.within_genus(acc, sequence, genus)
                stages.extend(path)
                for species, hit in more.items():
                    better(hits, species, hit)
        qualifying = {s: h for s, h in hits.items() if h[0] > SPECIES_BOUNDARY}
        genera = {self.refs.species_genus[s] for s in qualifying}
        if len(genera) > 1:
            return hits, None, "cross_genus_ambiguity", [], stages
        species, decision, sources = classification_decision(hits, self.statuses)
        return hits, species, decision, sources, stages

    def forget(self, acc):
        self.expanded_groups.pop(acc, None)
        self.expanded_genera.discard(acc)
        self.queries.pop(acc, None)
        self.scan_cache.pop(acc, None)
        self.group_cache.pop(acc, None)
