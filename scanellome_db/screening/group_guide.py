"""Order candidate group searches with temporary nucleotide guide trees.

The query is a tip of the tree inferred for its batch. Its label is never used
as evidence. Exact identity, curation and ambiguity checks remain authoritative.
"""
from collections import Counter
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

from ..config import GROUPS, UNCLASSIFIED
from ..core import write_tsv
from ..visualization.collect import canonical_fasta
from .phylogeny import NucleotideGuide

BATCH = 150
SEED = 20261219


def _digest(text):
    return sha256(text.encode("ascii")).hexdigest()


def _infer(records, threads, deadline, *, paired=False):
    """Use the candidate aligner and a bounded IQ-TREE 2 search for ordering."""
    from ..iq_engine import _run

    iq = shutil.which("iqtree2") or shutil.which("iqtree")
    if not iq or not shutil.which("mafft"):
        raise RuntimeError("tools_unavailable")
    env = {k: os.environ[k] for k in ("PATH", "MAFFT_BINARIES") if k in os.environ}
    env.update(LC_ALL="C", OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1")
    with TemporaryDirectory(prefix="candidate-groups-") as directory:
        work = Path(directory)
        payload = canonical_fasta(records)
        (work / "input.fa").write_bytes(payload)
        version = _run([iq, "--version"], work, env, deadline, capture=True)
        if not re.search(r"IQ-TREE.*version 2\.", version):
            raise RuntimeError("unsupported_iqtree")
        _run([sys.executable, "-m", "scanellome_db.iq_engine", str(work), str(threads)],
             Path(__file__).resolve().parents[2],
             dict(env, PYTHONPATH=os.pathsep.join(filter(None, sys.path))), deadline)

        def infer(molecule, alignment, seqtype, model, prefix):
            args = ["-s", alignment, "--seqtype", seqtype, "-m", model,
                    "-nt", str(threads), "-seed", str(SEED), "-fast", "--prefix", prefix]
            _run([iq, *args], work, env, deadline, capture=True)
            tree = (work / (prefix + ".treefile")).read_text(encoding="ascii").strip()
            return dict(molecule=molecule, input_sha256=sha256(payload).hexdigest(),
                        tree_sha256=_digest(tree), newick=tree, iqtree=version.splitlines()[0], argv=args)

        nt = infer("nt", "aligned-codons.fasta", "DNA", "GTR+F+G4", "guide")
        if not paired:
            return nt
        aa = infer("aa", "aligned-aa.fasta", "AA", "LG+F+G4", "protein")
        return {"nt": nt, "aa": aa}


class GroupGuide:
    """Batch guide with audited fallbacks, including changes during curation."""

    def __init__(self):
        self.predictions = {}
        self.used = {}

    def plan(self, refs, passing, blocked, reports, threads):
        deadline = time.monotonic() + 45 * 60
        for genus in sorted(set(refs.groups) & GROUPS.keys()):
            queries = sorted((acc, seq) for acc, seq, src, _ in passing
                             if src in (genus, UNCLASSIFIED))
            if not queries:
                continue
            roots = tuple(sorted(r for r in refs.roots[genus] if not r.endswith("-NA")))
            for pos in range(0, len(queries), BATCH):
                batch = queries[pos:pos+BATCH]
                group_rows = refs.groups[genus]
                omit = set(blocked) | {acc for acc, _ in batch}
                references = sorted((root, acc, seq) for root in roots
                                    for _, acc, seq in group_rows.get(root, ()) if acc not in omit)
                # Synthetic tip IDs avoid collisions, label parsing and self matches.
                labels = {f"R{i}": root for i, (root, _, _) in enumerate(references)}
                records = {f"R{i}": seq for i, (_, _, seq) in enumerate(references)}
                records.update({f"Q{i}": seq for i, (_, seq) in enumerate(batch)})
                reason = None
                tag = f"{genus}-{1+pos//BATCH}"
                if len(roots) < 2:
                    reason = "single_group"
                elif set(labels.values()) != set(roots):
                    reason = "missing_group"
                elif len(records) < 4:
                    reason = "too_few_tips"
                elif time.monotonic() >= deadline:
                    reason = "time_limit"
                else:
                    try:
                        result = _infer(records, threads, deadline)
                        guide = NucleotideGuide(result, records)
                    except subprocess.TimeoutExpired:
                        reason = "time_limit"
                    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
                        reason = str(exc) if str(exc) in {"tools_unavailable", "unsupported_iqtree"} else "tree_failed"
                    else:
                        root = reports / "group_guides"
                        root.mkdir(exist_ok=True)
                        result["references"] = {f"R{i}": [acc, group] for i, (group, acc, _) in enumerate(references)}
                        result["queries"] = {f"Q{i}": a for i, (a, _) in enumerate(batch)}
                        (root / (tag + ".json")).write_text(json.dumps(result, sort_keys=True) + "\n")
                for i, (acc, seq) in enumerate(batch):
                    if reason:
                        ranked, method = (), reason
                    else:
                        order = guide.order(f"Q{i}", roots, labels)
                        ranked, method = order.groups, order.reason
                    self.predictions[genus, acc] = (_digest(seq), ranked, method, tag)

    def order(self, genus, acc, sequence, roots, fallback):
        result = self.predictions.get((genus, acc))
        if result is None:
            return fallback
        digest, ranked, reason, tag = result
        if _digest(sequence) != digest:
            reason = "sequence_changed"
        guided = reason == "patristic_distance"
        ordered = list(ranked) + [r for r in roots if r not in ranked] if guided else list(fallback)
        self.used[genus, acc] = (acc, genus, tag, reason, ordered[0] if guided else "",
                                 ",".join(ordered + [r for r in roots if r not in ordered]))
        return ordered

    def predicted(self, genus, acc):
        row = self.used.get((genus, acc))
        return row[4] if row and row[3] == "patristic_distance" else None

    def save(self, reports):
        write_tsv(reports / "group_preclassification.tsv",
                  ["accession", "genus", "batch", "method", "predicted_group", "search_order"],
                  [self.used[key] for key in sorted(self.used)])
        print("Group preclassification", dict(Counter(row[3] for row in self.used.values())), flush=True)
