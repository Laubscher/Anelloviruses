"""Deadline-aware MAFFT alignment and resumable, unconstrained IQ-TREE 2 inference."""

from collections import Counter
from dataclasses import dataclass
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys
import time

from Bio import Phylo

from .core import atomic_bytes, digest, read_fasta


_MODELS = {"nt": ("aligned-codons.fasta", "DNA", "GTR+F+G4"),
           "aa": ("aligned-aa.fasta", "AA", "LG+F+G4")}
_RESULTS = ("ml.treefile", "ml.iqtree", "ml.log")
_SUPPORT = re.compile(r"(\d+(?:\.\d+)?)/(\d+(?:\.\d+)?)")


def arguments(molecule, threads, seed):
    alignment, alphabet, model = _MODELS[molecule]
    return ["-s", alignment, "--seqtype", alphabet, "-m", model, "-nt", str(threads),
            "-seed", str(seed), "-B", "1000", "--alrt", "1000", "-bnni",
            "--cptime", "30", "--prefix", "ml"]


def _check_tree(path, names):
    tree = Phylo.read(path, "newick")
    pending = [tree.root]
    tips = Counter()
    supported = 0
    while pending:
        node = pending.pop()
        if node is not tree.root:
            length = node.branch_length
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError("Invalid IQ-TREE branch length")
        if not node.clades:
            tips[node.name] += 1
            continue
        if len(node.clades) < 2:
            raise ValueError("Invalid IQ-TREE internal node")
        pending.extend(node.clades)
        if node is tree.root:
            continue
        # Reinstating identical tips can create support-free zero-length splits.
        if node.name is None and node.confidence is None and length <= 1e-5:
            continue
        pair = _SUPPORT.fullmatch(node.name or "")
        if pair is None or any(float(x) > 100 for x in pair.groups()):
            raise ValueError("Invalid SH-aLRT/UFBoot support")
        supported += 1
    if tips != Counter(names):
        raise ValueError("IQ-TREE tips differ from the input")
    if not supported:
        raise ValueError("IQ-TREE did not produce dual branch supports")


def _run(argv, cwd, env, deadline, *, capture=False):
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise subprocess.TimeoutExpired(argv, 0)
    proc = subprocess.Popen(
        argv, cwd=cwd, env=env, start_new_session=True, stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.STDOUT if capture else None, text=True,
    )
    try:
        text = proc.communicate(timeout=None if math.isinf(remaining) else remaining)[0]
    except BaseException:
        # MAFFT has children of its own. Stop the entire job before copying files.
        for sig in (signal.SIGTERM, signal.SIGKILL):
            try:
                os.killpg(proc.pid, sig)
            except ProcessLookupError:
                break
            try:
                proc.wait(timeout=1)
            except subprocess.TimeoutExpired:
                pass
        proc.wait()
        raise
    if proc.returncode:
        raise subprocess.CalledProcessError(proc.returncode, argv, output=text)
    return text


@dataclass(frozen=True)
class PreparedAlignment:
    """The verified output of a separate, common MAFFT alignment job."""

    path: Path
    sha256: str
    mafft: str


def infer(work: Path, *, molecule: str, threads: int, seed: int, seconds: float,
          prepared: PreparedAlignment | None = None) -> bool:
    """Use a dedicated workspace. False means the deadline interrupted computation."""
    work = Path(os.path.abspath(work))
    if molecule not in _MODELS or any(type(i) is not int or i < 1 for i in (threads, seed)):
        raise ValueError("Invalid molecule, thread count or seed")
    if seconds <= 0:
        return False
    deadline = time.monotonic() + seconds
    if work.resolve() != work or any(p.is_symlink() or not p.is_file() or p.stat().st_nlink != 1
                                     for p in work.iterdir()):
        raise ValueError("IQ-TREE requires a dedicated directory of regular files")
    source = work / "input.fa"
    names = [name for name, _ in read_fasta(source)]
    if (len(names) < 4 or len(names) != len(set(names)) or
            any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", n) for n in names)):
        raise ValueError("Expected at least four unique, accession-only FASTA records")

    env = {key: os.environ[key] for key in ("PATH", "MAFFT_BINARIES") if key in os.environ}
    env.update(LC_ALL="C", OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1")
    iq = shutil.which("iqtree2") or shutil.which("iqtree")
    if not iq:
        raise RuntimeError("Install IQ-TREE 2")
    try:
        iq_version = _run([iq, "--version"], work, env, deadline, capture=True).strip().splitlines()[0]
        mafft = (prepared.mafft if prepared is not None else
                 _run(["mafft", "--version"], work, env, deadline, capture=True).strip().splitlines()[0])
    except subprocess.TimeoutExpired:
        return False
    if not re.search(r"IQ-TREE.*version 2\.", iq_version):
        raise RuntimeError("Expected IQ-TREE 2, found " + iq_version)

    alignment = _MODELS[molecule][0]
    argv = arguments(molecule, threads, seed)
    settings = dict(input_sha256=digest(source), mafft=mafft, iqtree=iq_version,
                    method="mafft-auto-protein-x-v1", argv=argv)
    if prepared is not None:
        settings.update(method="shared-mafft-v1", prepared_sha256=prepared.sha256)
    marker = work / "iq-state.json"
    checkpoint = work / "ml.ckp.gz"
    state = {}

    def save():
        atomic_bytes(marker, (json.dumps(state, sort_keys=True) + "\n").encode())

    if marker.exists():
        state = json.loads(marker.read_bytes())
        if state.get("settings") != settings:
            raise ValueError("Input, settings or tool version changed. Use a fresh workspace.")
    elif any(work.glob("ml.*")) or any(work.glob("aligned-*.fasta")):
        raise ValueError("IQ-TREE output has no matching manifest")
    else:
        state["settings"] = settings
        save()

    if "alignment" not in state:
        if checkpoint.exists():
            raise ValueError("IQ-TREE checkpoint lacks alignment provenance")
        if prepared is not None:
            atomic_bytes(work / alignment, prepared.path.read_bytes())
        else:
            # Use a separate process group so the same deadline includes MAFFT.
            try:
                _run([sys.executable, "-m", __name__, str(work), str(threads)],
                     Path(__file__).resolve().parents[1],
                     dict(env, PYTHONPATH=os.pathsep.join(filter(None, sys.path))), deadline)
            except subprocess.TimeoutExpired:
                return False
        state["alignment"] = digest(work / alignment)
        save()
    if (prepared is not None and state["alignment"] != prepared.sha256
            or digest(work / alignment) != state["alignment"]):
        raise ValueError("IQ-TREE input alignment changed")

    if "results" in state:
        if state["results"] != {k: digest(work / k) for k in _RESULTS}:
            raise ValueError("Saved IQ-TREE results changed")
    else:
        if state.get("checkpoint") and (
            not checkpoint.exists() or state["checkpoint"] != digest(checkpoint)
        ):
            raise ValueError("Missing or changed IQ-TREE checkpoint")
        if state.pop("checkpoint", None):
            save()
        try:
            _run([iq, *argv], work, env, deadline)
        except subprocess.TimeoutExpired:
            if checkpoint.exists() and checkpoint.stat().st_size:
                state["checkpoint"] = digest(checkpoint)
            else:
                # No checkpoint yet. Remove only this run's unfinished outputs.
                for name in (*_RESULTS, "ml.ckp.gz", "ml.ckp.gz.tmp", "ml.bionj",
                             "ml.mldist", "ml.ufboot", "ml.contree", "ml.splits.nex"):
                    (work / name).unlink(missing_ok=True)
            save()
            return False
    _check_tree(work / "ml.treefile", names)
    if "results" not in state:
        state["results"] = {k: digest(work / k) for k in _RESULTS}
        save()
    return True


if __name__ == "__main__":
    from .visualization.protein import align_proteins

    align_proteins(Path(sys.argv[1]), int(sys.argv[2]), os.environ.copy(), translation="protein-x")
