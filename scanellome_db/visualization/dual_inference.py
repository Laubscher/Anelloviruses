"""One MAFFT alignment, two independent IQ-TREE 2 jobs, one verified pair."""

from contextlib import contextmanager
import hashlib
import io
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from Bio.SeqIO.FastaIO import SimpleFastaParser

from .. import iq_engine as engine
from ..config import locked
from ..core import atomic_bytes, digest, read_fasta
from . import protein


SEED = 20261219
ALIGNMENTS = {"nt": "aligned-codons.fasta", "aa": "aligned-aa.fasta"}
MODELS = {k: engine.arguments(k, 1, SEED)[5] for k in ALIGNMENTS}
TREES = {"nt": "tree.nwk", "aa": "tree-aa.nwk"}


def _encode(data):
    return (json.dumps(data, sort_keys=True) + "\n").encode()


def _hash(data):
    return hashlib.sha256(data).hexdigest()


def _checked(path):
    if path.is_symlink() or not path.is_file() or path.stat().st_nlink != 1:
        raise ValueError("Expected a regular IQ-TREE file: " + str(path))
    return path


def _directory(path):
    if not path.is_absolute() or path.resolve() != path:
        raise ValueError("Expected an absolute directory without symlinks: " + str(path))
    path.mkdir(parents=True, exist_ok=True)
    return path


def _source(folder, threads):
    if type(threads) is not int or threads < 1:
        raise ValueError("Invalid IQ-TREE thread count")
    folder = Path(os.path.abspath(folder))
    if folder.resolve() != folder:
        raise ValueError("Unexpected IQ-TREE directory symlink")
    records = read_fasta(_checked(folder / "input.fa"))
    names = [key for key, _ in records]
    if (len(names) < 4 or len(names) != len(set(names))
            or any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", k) for k in names)):
        raise ValueError("Expected at least four unique, accession-only FASTA records")
    return folder, dict(records)


def _deadline():
    value = os.environ.get("SCANELLOME_IQ_DEADLINE")
    if value is None:
        return math.inf
    seconds = float(value) - time.time()
    if not math.isfinite(seconds):
        raise ValueError("Invalid IQ-TREE deadline")
    if seconds <= 0:
        raise TimeoutError("IQ-TREE time budget exhausted")
    return time.monotonic() + seconds


def _env(threads):
    env = {k: os.environ[k] for k in ("PATH", "MAFFT_BINARIES") if k in os.environ}
    return dict(env, LC_ALL="C", OMP_NUM_THREADS=str(threads), OPENBLAS_NUM_THREADS="1")


def _version(tool, folder, threads, deadline):
    if not tool:
        raise RuntimeError("Install IQ-TREE 2")
    try:
        text = engine._run([tool, "--version"], folder, _env(threads), deadline, capture=True)
    except subprocess.TimeoutExpired as exc:
        raise TimeoutError("Time budget exhausted checking tool versions") from exc
    if not text or not text.strip():
        raise RuntimeError("Missing tool version: " + tool)
    return text.strip().splitlines()[0]


@contextmanager
def _workspace(stage, settings):
    root = os.environ.get("SCANELLOME_IQ_CACHE")
    if not root:
        with tempfile.TemporaryDirectory(prefix="scanellome-iq-") as directory:
            yield Path(directory)
        return
    work = _directory(Path(root) / stage / _hash(_encode(settings)))
    with locked(work):
        for path in work.iterdir():
            _checked(path)
        yield work


def _alignment_policy(source, translation, threads, mafft):
    if translation not in ("strict", "protein-x", "public") or not isinstance(mafft, str) or not mafft:
        raise ValueError("Invalid alignment policy")
    if type(threads) is not int or threads < 1:
        raise ValueError("Invalid MAFFT thread count")
    return dict(method="shared-mafft-v1", translation=translation, threads=threads, mafft=mafft,
                input_sha256=digest(source), protein_sha256=digest(protein.__file__),
                codons_sha256=digest(Path(__file__).parents[1] / "codons.py"))


def _alignment_data(folder, policy):
    return dict(**policy, alignment_sha256={k: digest(_checked(folder / name))
                                          for k, name in ALIGNMENTS.items()},
                log_sha256=digest(_checked(folder / "align.log")))


def _read_alignment(folder):
    data = json.loads(_checked(folder / "alignment.json").read_bytes())
    policy = _alignment_policy(folder / "input.fa", data["translation"], data["threads"], data["mafft"])
    if data != _alignment_data(folder, policy):
        raise ValueError("Changed alignment, input or translation policy")
    return data


def align_job(folder, threads, *, translation):
    """Persist the two projections and provenance together, independently of metadata."""
    deadline = _deadline()
    folder, _ = _source(folder, threads)
    mafft = _version("mafft", folder, threads, deadline)
    policy = _alignment_policy(folder / "input.fa", translation, threads, mafft)
    with _workspace("alignment", policy) as work:
        marker = work / "alignment.json"
        if marker.exists():
            data = json.loads(marker.read_bytes())
            if data != _alignment_data(work, policy):
                raise ValueError("Cached alignment changed")
        else:
            atomic_bytes(work / "input.fa", (folder / "input.fa").read_bytes())
            # Include translation, MAFFT and codon projection in the same time budget.
            env = dict(_env(threads), PYTHONPATH=os.pathsep.join(filter(None, sys.path)))
            try:
                engine._run([sys.executable, "-B", "-m", "scanellome_db.visualization.dual_inference",
                             str(work), str(threads), translation],
                            Path(__file__).resolve().parents[2], env, deadline)
            except subprocess.TimeoutExpired as exc:
                raise TimeoutError("Time budget exhausted during alignment") from exc
            if digest(work / "input.fa") != policy["input_sha256"]:
                raise ValueError("Changed alignment input")
            data = _alignment_data(work, policy)
            atomic_bytes(marker, _encode(data))
        for name in (*ALIGNMENTS.values(), "align.log", "alignment.json"):
            atomic_bytes(folder / name, (work / name).read_bytes())
    return data


def _iq_version(line):
    match = re.search(r"IQ-TREE.*version (2\.\d+(?:\.\d+)*)", line)
    if not match:
        raise RuntimeError("Expected IQ-TREE 2, found " + line)
    return match[1]


def _result(alignment, molecule, threads, iq, raw):
    return dict(molecule=molecule, iqtree=iq, version=_iq_version(iq),
                argv=engine.arguments(molecule, threads, SEED),
                alignment_manifest_sha256=_hash(_encode(alignment)), tree_sha256=_hash(raw))


def molecule_job(folder, threads, *, molecule):
    """Run or resume only this molecule. Results are portable without tool caches."""
    deadline = _deadline()
    folder, _ = _source(folder, threads)
    if molecule not in ALIGNMENTS:
        raise ValueError("Expected nt or aa")
    alignment = _read_alignment(folder)
    iq = _version(shutil.which("iqtree2") or shutil.which("iqtree"), folder, threads, deadline)
    _iq_version(iq)
    # MAFFT logs can contain timings. Their digest is not part of the inference key.
    policy = {k: v for k, v in alignment.items() if k != "log_sha256"}
    key = dict(alignment=policy, iqtree=iq, engine_sha256=digest(engine.__file__),
               argv=engine.arguments(molecule, threads, SEED))
    with _workspace(molecule, key) as work:
        source = work / "input.fa"
        if not source.exists():
            atomic_bytes(source, (folder / "input.fa").read_bytes())
        if digest(source) != alignment["input_sha256"]:
            raise ValueError("Changed IQ-TREE input")
        prepared = engine.PreparedAlignment(folder / ALIGNMENTS[molecule],
                                            alignment["alignment_sha256"][molecule],
                                            alignment["mafft"])
        if not engine.infer(work, molecule=molecule, threads=threads, seed=SEED,
                            seconds=deadline - time.monotonic(), prepared=prepared):
            raise TimeoutError("IQ-TREE " + molecule + " incomplete; retry with the matching cache")
        state = json.loads(_checked(work / "iq-state.json").read_bytes())
        if state["settings"]["iqtree"] != iq:
            raise ValueError("IQ-TREE version changed during inference")
        raw = _checked(work / "ml.treefile").read_bytes()
        if state["results"]["ml.treefile"] != _hash(raw):
            raise ValueError("IQ-TREE results changed")
        raw = raw.strip()
        data = _result(alignment, molecule, threads, iq, raw)
        # Keep the verified result and report in the cache, not the quadratic
        # distance matrix or the 1,000 replicate trees. Paused jobs retain everything.
        for name in ("ml.mldist", "ml.ufboot", "ml.ckp.gz", "ml.splits.nex"):
            (work / name).unlink(missing_ok=True)
    target = _directory(folder / molecule)
    atomic_bytes(target / "tree.nwk", raw)
    atomic_bytes(target / "result.json", _encode(data))
    return data


def _check_projection(folder, records, translation):
    """Check the projected triplets, including gap positions, before accepting either tree."""
    width, seen = None, set()
    with (folder / ALIGNMENTS["aa"]).open() as proteins, (folder / ALIGNMENTS["nt"]).open() as dna:
        for (key, aa), (other, nt) in zip(SimpleFastaParser(proteins), SimpleFastaParser(dna), strict=True):
            if key != other or key in seen or key not in records:
                raise ValueError("Mismatched alignment accessions")
            seen.add(key)
            sequence = records[key]
            if translation == "strict":
                peptide, coding = protein.translate_orf1(sequence, key), sequence[:-3]
            elif translation == "public":
                peptide, coding = protein.translate_public(sequence, key)
            else:
                peptide, coding, _ = protein.translate_preview(sequence, key)
            if width is None:
                width = len(aa)
            if (len(aa) != width or len(nt) != 3 * width or aa.upper().replace("-", "") != peptide
                    or nt.upper().replace("-", "") != coding
                    or any(not nt.startswith("---", 3 * i) for i, c in enumerate(aa) if c == "-")):
                raise ValueError("Invalid shared codon projection for " + key)
    if seen != records.keys():
        raise ValueError("Incomplete shared alignment")


def pair_job(folder, threads):
    """Only expose a paired tree after validating both artifacts against the same input."""
    folder, records = _source(folder, threads)
    alignment = _read_alignment(folder)
    _check_projection(folder, records, alignment["translation"])
    trees, versions = {}, set()
    for molecule in ALIGNMENTS:
        path = folder / molecule
        if path.is_symlink() or not path.is_dir():
            raise ValueError("Missing or invalid IQ-TREE " + molecule + " result")
        raw = _checked(path / "tree.nwk").read_bytes().strip()
        record = json.loads(_checked(path / "result.json").read_bytes())
        if record != _result(alignment, molecule, threads, record["iqtree"], raw):
            raise ValueError("Inconsistent IQ-TREE " + molecule + " result")
        if not raw.endswith(b";") or not re.fullmatch(rb"[a-zA-Z0-9_:.(),/+\s-]+;", raw):
            raise ValueError("Invalid IQ-TREE Newick")
        engine._check_tree(io.StringIO(raw.decode("ascii")), records.keys())
        trees[molecule] = raw
        versions.add(record["iqtree"])
    if len(versions) != 1:
        raise ValueError("Mismatched IQ-TREE versions")
    data = dict(version=_iq_version(versions.pop()), models=MODELS, seed=SEED, ufboot=1000, sh_alrt=1000,
                mafft=alignment["mafft"], translation=alignment["translation"],
                input_sha256=alignment["input_sha256"], alignment_sha256=alignment["alignment_sha256"],
                tree_sha256={k: _hash(v) for k, v in trees.items()})
    for k, raw in trees.items():
        atomic_bytes(folder / TREES[k], raw)
    atomic_bytes(folder / "iq.json", _encode(data))
    return data


def infer_pair(folder, threads, *, translation):
    align_job(folder, threads, translation=translation)
    for molecule in ALIGNMENTS:
        molecule_job(folder, threads, molecule=molecule)
    return pair_job(folder, threads)


if __name__ == "__main__":
    protein.align_proteins(Path(sys.argv[1]), int(sys.argv[2]), os.environ.copy(), translation=sys.argv[3])
