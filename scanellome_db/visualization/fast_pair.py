"""Paired FastTree previews on the verified shared MAFFT alignment."""

import json
import re
import shutil
import subprocess

from ..core import atomic_bytes, digest
from . import dual_inference as shared
from .dual_trees import FASTTREE_MODELS, validate_pair


def infer_pair(folder, threads, *, translation="protein-x"):
    """Build both candidate topologies in one job. Public trees stay on IQ-TREE."""
    if translation not in ("protein-x", "strict"):
        raise ValueError("Expected a candidate translation policy")
    folder, records = shared._source(folder, threads)
    tool = (shutil.which("fasttreeMP") or shutil.which("FastTreeMP")
            or shutil.which("fasttree") or shutil.which("FastTree"))
    if not tool:
        raise RuntimeError("Install FastTree 2")
    env, deadline = shared._env(threads), shared._deadline()

    def run(args, cwd, *, capture=False):
        try:
            return shared.engine._run([tool, *args], cwd, env, deadline, capture=capture)
        except subprocess.TimeoutExpired as exc:
            raise TimeoutError("Time budget exhausted during FastTree inference") from exc

    version = re.search(r"FastTree (2(?:\.\d+)+)\b", run(["-help"], folder, capture=True))
    if not version:
        raise RuntimeError("Expected FastTree 2")
    shared.align_job(folder, threads, translation=translation)
    alignment = shared._read_alignment(folder)
    shared._check_projection(folder, records, translation)
    settings = dict(engine="FastTree", version=version[1], models=FASTTREE_MODELS,
                    mafft=alignment["mafft"], translation=translation,
                    input_sha256=alignment["input_sha256"], alignment_sha256=alignment["alignment_sha256"])
    options = {"nt": ["-nt", "-gtr"], "aa": ["-lg"]}
    key = dict(settings=settings, binary=digest(tool), threads=threads, options=options)
    with shared._workspace("fasttree", key) as work:
        marker = work / "pair.json"
        if not marker.exists():
            for key, flags in options.items():
                target = work / shared.TREES[key]
                target.unlink(missing_ok=True)
                run([*flags, "-out", target.name, str(folder / shared.ALIGNMENTS[key])], work)
        trees = {k: shared._checked(work / name).read_bytes().strip() for k, name in shared.TREES.items()}
        meta = dict(**settings, tree_sha256={k: shared._hash(raw) for k, raw in trees.items()})
        if marker.exists() and json.loads(marker.read_bytes()) != meta:
            raise ValueError("Cached FastTree pair changed")
        validate_pair(meta, trees["nt"].decode("ascii"), trees["aa"].decode("ascii"), records)
        if shared._read_alignment(folder) != alignment:
            raise ValueError("Changed FastTree input or alignment")
        atomic_bytes(marker, shared._encode(meta))
    for key, raw in trees.items():
        atomic_bytes(folder / shared.TREES[key], raw)
    # Keep the paired artifact layout readable by the existing collector and viewer.
    atomic_bytes(folder / "iq.json", shared._encode(meta))
    return meta
