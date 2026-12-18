"""Group prediction, species assignment and rechecks of no_sp records."""

from collections import defaultdict
import time
from .core import accession, read_fasta, classification_decision
from .config import GENERA, GROUPS, UNCLASSIFIED, genus_directories


class References:
    def __init__(self, src, genera=None):
        self.src = src
        self.genera = list(genera or GENERA.values())
        self.roots, self.by_root, self.species_path, self.species_genus = {}, {}, {}, {}
        self.groups = {}
        self.reference_paths = {}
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
                    self.reference_paths[("species", root.name, species, acc)] = path
                    refs.append((species, acc, sequence))
            if not any(self.by_root[r] for r in self.roots[genus]):
                raise ValueError("Missing references for " + genus)
            if genus in GROUPS:
                group_path = src / ("db_Group-" + GROUPS[genus])
                refs = self.groups[genus] = defaultdict(list)
                for path in sorted(group_path.glob("*/*.fasta")):
                    label = path.parent.name
                    group = label.rsplit("-", 1)[-1]
                    # Beta-B2 maps to the 2025 NA folder.
                    suffix = (
                        "NA" if genus == GENERA["beta"] and group == "B2" else group
                    )
                    root = "db_" + genus + "-" + suffix
                    if root not in self.roots[genus]:
                        raise ValueError(
                            "Missing group database - " + label + " -> " + root
                        )
                    for header, sequence in read_fasta(path):
                        acc = accession(header)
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
        self.group_cache = {}
        self.scan_cache = {}
        self.exhaustive_groups = False
        self.expanded_groups = set()
        self.expanded_genera = set()
        self.last_progress = time.monotonic()

    def preclassify(self, acc, sequence, genus):
        key = (acc, genus)
        if key not in self.group_cache:
            found = {}
            for root, refs in self.refs.groups.get(genus, {}).items():
                best = {}
                results = self.comparator.compare_many(
                    (r[2] for r in refs), sequence, minimum=64
                )
                for (label, ref_acc, reference), result in zip(refs, results):
                    if result is not None:
                        score, matches, denominator = result
                        better(best, root, (score, ref_acc, matches, denominator))
                if root in best and best[root][0] >= 64:
                    found[root] = best[root]
            self.group_cache[key] = found
        return self.group_cache[key]

    def scan(self, acc, sequence, roots):
        hits = {}
        for root in roots:
            key = (acc, root)
            processed, previous = self.scan_cache.get(key, (0, {}))
            refs = self.refs.by_root[root]
            new_refs = refs[processed:]
            results = self.comparator.compare_many(
                (r[2] for r in new_refs), sequence, minimum=69
            )
            for (species, ref_acc, reference), result in zip(new_refs, results):
                if result is not None and result[0] >= 69:
                    score, matches, denominator = result
                    better(previous, species, (score, ref_acc, matches, denominator))
                if time.monotonic() - self.last_progress >= 30:
                    print(f"{acc} - {root}", flush=True)
                    self.last_progress = time.monotonic()
            self.scan_cache[key] = (len(refs), previous)
            for species, hit in previous.items():
                better(hits, species, hit)
        return hits

    def within_genus(self, acc, sequence, genus):
        groups = self.preclassify(acc, sequence, genus)
        roots = self.refs.roots[genus]
        first = sorted(groups) if groups else roots
        hits = self.scan(acc, sequence, first)
        stages = [genus + (":predicted_group" if groups else ":all_groups")]
        key = (acc, genus)
        if set(first) != set(roots) and (self.exhaustive_groups or not any(h[0] > 69 for h in hits.values())):
            self.expanded_groups.add(key)
        if key in self.expanded_groups:
            for species, hit in self.scan(
                acc, sequence, [r for r in roots if r not in first]
            ).items():
                better(hits, species, hit)
            stages.append(genus + ":other_groups")
        return hits, stages

    def decide(self, acc, sequence, source_genus):
        hits, stages = {}, []
        if source_genus != UNCLASSIFIED:
            hits, stages = self.within_genus(acc, sequence, source_genus)
        if not any(h[0] > 69 for h in hits.values()):
            self.expanded_genera.add(acc)
        if acc in self.expanded_genera:
            for genus in self.refs.genera:
                if genus == source_genus:
                    continue
                more, path = self.within_genus(acc, sequence, genus)
                stages.extend(path)
                for species, hit in more.items():
                    better(hits, species, hit)
        qualifying = {s: h for s, h in hits.items() if h[0] > 69}
        genera = {self.refs.species_genus[s] for s in qualifying}
        if len(genera) > 1:
            return hits, None, "cross_genus_ambiguity", [], stages
        species, decision, sources = classification_decision(hits, self.statuses)
        return hits, species, decision, sources, stages

    def forget(self, acc):
        self.expanded_groups = {key for key in self.expanded_groups if key[0] != acc}
        self.expanded_genera.discard(acc)
        for cache in (self.scan_cache, self.group_cache):
            for key in [k for k in cache if k[0] == acc]:
                del cache[key]
