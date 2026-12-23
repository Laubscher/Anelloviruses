"""Cross-genus NT and AA placement for review, independent of species assignment."""
from collections import Counter, defaultdict
from hashlib import sha256
import subprocess
import time

from ..candidate_state import load_candidate
from ..config import GENERA, GROUPS, save_json
from ..core import accession, records, write_tsv
from ..metadata import fields
from ..mirror_catalog import exemplars, ictv_genus
from ..registry import BLOCKED, PENDING_TAXONOMY, parse
from .group_guide import BATCH, _infer
from .phylogeny import NucleotideGuide


def panel(repo, queries):
    """Read retained exemplars only. Neither study labels nor queries are anchors."""
    from ..candidate_pages import group_of
    from .external_panel import load_panel

    excluded = set(queries)
    excluded.update(a for a, entry in parse(repo.history.read_bytes()).items()
                    if entry.status in BLOCKED or PENDING_TAXONOMY in entry.reason.split("|"))
    labels = exemplars()
    refs = {}
    for genus in GENERA.values():
        bundle = load_candidate(repo, genus)
        if not bundle:
            continue
        for header, sequence in records(bundle["files"].get("all_sequences.fasta", b"").decode()):
            acc = accession(header)
            if acc in excluded or acc not in labels or labels[acc][0] != genus:
                continue
            tags = fields(header)
            if tags["GENUS"] != genus:
                raise ValueError("Mislabeled genus reference: " + acc)
            group = group_of(genus, tags) if genus in GROUPS else ""
            refs[acc] = (genus, group or "", sequence)
    for acc, (genus, sequence) in load_panel(repo.root).items():
        if genus in GENERA.values() or ictv_genus(acc) != genus:
            raise ValueError("Invalid external genus reference: " + acc)
        if acc not in excluded:
            refs[acc] = (genus, "", sequence)
    counts = Counter(seq for _, _, seq in refs.values())
    return {a: refs[a] for a in sorted(refs) if counts[refs[a][2]] == 1}


class GenusGuide(NucleotideGuide):
    """Walk validated unrooted guides from the query, independently of rooting."""

    def walk(self, start):
        path = [(start, None, 0, 0)]
        for node, parent, d, _ in path:
            path.extend((child, node, d + length, length)
                        for child, length in self._edges[node] if child is not parent)
        return path

    def predict(self, key, labels):
        if self._fallback or key not in self._tips or key in labels or not labels.keys() <= self._tips.keys():
            raise ValueError("Missing or incompatible genus guide")
        # Use the smallest resolved query-side split with >=2 independent
        # anchors. Unlabelled queries, arbitrary rooting and zero edges cannot vote.
        below = defaultdict(set)
        distance = {}
        cuts = []
        for node, parent, d, length in reversed(self.walk(self._tips[key])):
            if not node.clades and node.name in labels:
                below[node].add(node.name)
                distance[node.name] = d
            if parent is not None:
                below[parent].update(below[node])
            if length > 1e-6 and 0 < len(below[node]) <= len(labels) - 2:
                cuts.append(labels.keys() - below[node])
        if not cuts:
            return None
        size = min(map(len, cuts))
        best = [cut for cut in cuts if len(cut) == size]
        anchors = best[0]
        if any(cut != anchors for cut in best) or len({labels[a][0] for a in anchors}) != 1:
            return None
        genus = labels[next(iter(anchors))][0]
        other = [distance[a] for a in labels if labels[a][0] != genus]
        nearest = sorted(anchors, key=lambda a: (distance[a], a))
        if not other or min(other) <= distance[nearest[1]] + 1e-10:
            return None
        # Reject remote sisters outside the observed range of the genus.
        closest = nearest[0]
        span = max(d for node, _, d, _ in self.walk(self._tips[closest])
                   if not node.clades and node.name in labels and labels[node.name][0] == genus)
        if distance[closest] > span + 1e-10:
            return None
        groups = {labels[a][1] for a in anchors}
        return dict(genus=genus, group=groups.pop() if len(groups) == 1 else "",
                    anchors=sorted(anchors), nearest=closest, distance=round(distance[closest], 8))


def decide(nt, aa, *, study="", partial=False, other=(), unavailable=False):
    """Only concordant guides can open a provisional genus review."""
    signals = {v["genus"] for v in (nt, aa) if v} | {x for x in (*other, study) if x}
    hint = dict(genus="", group="", method="unresolved", reference_count=0)
    if partial:
        hint["method"] = "partial"
    elif len(signals) > 1:
        hint["method"] = "conflict"
    elif unavailable:
        hint["method"] = "unavailable"
    elif nt and aa:
        count = min(len(item["anchors"]) for item in (nt, aa))
        if count >= 2:
            group = nt["group"] if nt["group"] == aa["group"] else ""
            hint.update(genus=nt["genus"], group=group, reference_count=count,
                        method="clade_and_study" if study else "clade")
    return hint


def infer(refs, queries, folder, threads):
    """Infer two trees on one codon-aware alignment, without taxon constraints."""
    folder.mkdir(parents=True, exist_ok=True)
    labels = {a: (g, group) for a, (g, group, _) in refs.items()}
    write_tsv(folder / "references.tsv", ["accession", "genus", "group", "sequence_sha256"],
              [[a, g, k, sha256(seq.encode()).hexdigest()] for a, (g, k, seq) in refs.items()])
    keys = sorted(queries)
    deadline = time.monotonic() + 45 * 60
    reference_seqs = {a: seq for a, (_, _, seq) in refs.items()}
    if refs.keys() & queries.keys():
        raise ValueError("A query cannot serve as its own reference")
    results = {}
    for start in range(0, len(keys), BATCH):
        batch = keys[start:start + BATCH]
        tag = f"batch-{start//BATCH + 1}"
        seqs = reference_seqs | {key: queries[key] for key in batch}
        try:
            if len(set(g for g, _ in labels.values())) < 2 or len(seqs) < 4:
                raise RuntimeError("insufficient_reference_panel")
            pair = _infer(seqs, threads, deadline, paired=True)
            guides = {m: GenusGuide(pair[m], seqs, molecule=m) for m in ("nt", "aa")}
            calls = {key: {m: guide.predict(key, labels) for m, guide in guides.items()} for key in batch}
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError, ImportError) as exc:
            reason = str(exc) if str(exc) in {"tools_unavailable", "unsupported_iqtree",
                                              "insufficient_reference_panel"} else type(exc).__name__
            print("Genus guide unavailable", tag, reason, flush=True)
            for key in batch:
                results[key] = dict(batch=tag, error=reason)
        else:
            for m, tree in pair.items():
                (folder / f"{tag}-{m}.nwk").write_text(tree["newick"] + "\n", encoding="ascii")
            save_json(folder / (tag + ".json"), pair)
            for key in batch:
                results[key] = dict(batch=tag, **calls[key])
    return results
