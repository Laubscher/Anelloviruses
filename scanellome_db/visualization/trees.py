import argparse
import base64
import colorsys
import datetime
import gzip
import itertools
import json
import math
import os
import re
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from Bio import Phylo
from .collect import GENERA, read_genus
from .protein import align_proteins


def trace(graph, start):
    stack = [(start, None, 0, [start])]
    best = (0, [start])
    while stack:
        node, parent, dist, path = stack.pop()
        if dist > best[0]:
            best = dist, path
        for child, length in graph[node].items():
            if child != parent:
                stack.append((child, node, dist + length, path + [child]))
    return best


def oriented(tree):
    graph = defaultdict(dict)
    for n in tree.find_clades():
        for child in n.clades:
            length = child.branch_length
            if length is None or length < 0 or not math.isfinite(length):
                raise ValueError("Expected a finite non-negative branch length")
            graph[n][child] = graph[child][n] = length
    distance, path = trace(graph, trace(graph, tree.root)[1][-1])
    if distance == 0:
        return graph, tree.root
    half = distance / 2
    root = object()
    for u, v in zip(path, path[1:]):
        edge = graph[u][v]
        if half < edge:
            del graph[u][v], graph[v][u]
            graph[root][u] = graph[u][root] = half
            graph[root][v] = graph[v][root] = edge - half
            break
        half -= edge
    if len(graph[root]) != 2 or not math.isclose(
        trace(graph, root)[0], distance / 2, abs_tol=1e-8
    ):
        raise ValueError("Invalid midpoint root")
    return graph, root


def run_tree(folder, threads):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    align_proteins(folder, threads, env)
    with (
        (folder / "tree.nwk").open("wb") as out,
        (folder / "tree.log").open("wb") as log,
    ):
        subprocess.run(
            ["FastTree", "-nt", "-gtr", "aligned-codons.fasta"],
            cwd=folder,
            stdout=out,
            stderr=log,
            env=env,
            check=True,
        )


def record(folder, number):
    info = json.loads((folder / "metadata.json").read_text())
    parents = [item for item, v in info.items() if v["representative"]]
    species = Counter(v["species"] for v in info.values())
    tree = Phylo.read(folder / "tree.nwk", "newick")
    if Counter(n.name for n in tree.get_terminals()) != Counter(info.keys()):
        raise ValueError(f"Unexpected leaves for {folder}")
    if (
        len(info) != number["n"]
        or len(parents) != number["r"]
        or len(species) != number["sp"]
    ):
        raise ValueError(f"Inconsistent input counts in {folder}")
    graph, root = oriented(tree)
    ids = itertools.count(1)

    def convert(node, previous=None, dist=0):
        a = {"div": round(dist, 10)}
        if getattr(node, "name", None) in info:
            key = node.name
            x = info[key]
            a.update(
                species={"value": x["species"]},
                representative={
                    "value": "Representative"
                    if x["representative"]
                    else "Other accession"
                },
                accession=key,
            )
            return {"name": key, "node_attrs": a}, 1
        name = "NODE_%05d" % next(ids)
        kids = [
            convert(c, node, dist + l) for c, l in graph[node].items() if c != previous
        ]
        children = [k for k, n in sorted(kids, key=lambda v: (v[1], v[0]["name"]))]
        common = {c["node_attrs"].get("species", {}).get("value") for c in children}
        if len(common) == 1 and None not in common:
            a["species"] = {"value": common.pop()}
        return {"name": name, "node_attrs": a, "children": children}, sum(
            n for k, n in kids
        )

    tree, n = convert(root)
    return tree, species


def make(folder, number, release, revision, date, mafft, ft):
    genus = folder.name
    tree, sp = record(folder, number)
    align = (folder / "align.log").read_text()
    log = (folder / "tree.log").read_text()
    strategy = align.split("Strategy:")[1].strip().split()[0]
    bad, total = map(int, re.search(r"Bad splits: (\d+)/(\d+)", log).groups())
    distinct, all_n = map(int, re.search(r"Unique: (\d+)/(\d+)", log).groups())
    if all_n != number["n"]:
        raise ValueError("Leaf count mismatch")
    names = sorted(
        sp,
        key=lambda key: [int(v) if v.isdigit() else v for v in re.split(r"(\d+)", key)],
    )
    colors = ["#2565ae", "#c36928", "#258569", "#854ca6", "#c83e63", "#56667d"]
    while len(sp) > len(colors):
        rgb = colorsys.hls_to_rgb((len(colors) * 0.618034) % 1, 0.45, 0.65)
        colors.append("#" + "".join(f"{round(c * 255):02x}" for c in rgb))
    scales = [
        {
            "key": "species",
            "title": "SCANellome species",
            "type": "categorical",
            "scale": list(zip(names, colors)),
        },
        {
            "key": "representative",
            "title": f"Representative status",
            "type": "categorical",
            "scale": [["Representative", "#15796c"], ["Other accession", "#849aac"]],
        },
    ]
    desc = (
        f"**{genus} - {release}** All {number['n']} accessions in this genus are included. The star symbol marks the {number['r']} representatives in SCANellome Database. "
        "Species labels come from the database directories. Each accession appears once, even when sequences are identical.\n\n"
        f"**Methods** MAFFT {mafft} ({strategy}) aligned ORF1 amino acids. Each aligned residue was replaced with its original codon, without the terminal stop. FastTree {ft} (GTR + CAT) inferred the tree from this nucleotide alignment, midpoint-rooted for display. Branch lengths represent substitutions per site. "
        f"[Source directory](https://github.com/Laubscher/Anelloviruses/tree/{revision}/src)."
    )
    meta = {
        "title": genus + " - " + release,
        "updated": date,
        "colorings": scales,
        "filters": ["species", "representative"],
        "panels": ["tree"],
        "display_defaults": {
            "layout": "rect",
            "color_by": "species",
            "distance_measure": "div",
            "language": "en",
        },
        "description": desc,
    }
    result = {
        "name": genus,
        "version": release,
        "n": number["n"],
        "r": number["r"],
        "species": dict(sp),
        "revision": revision,
        "repVersion": number.get("rep_version", release),
        "method": strategy,
        "aligner": mafft,
        "fasttree": ft,
        "splits": total,
        "alternatives": bad,
        "unique": number["unique"],
        "distinctAligned": distinct,
        "json": {"version": "v2", "meta": meta, "tree": tree},
        "newick": (folder / "tree.nwk").read_text(),
    }
    result["fasta"] = {
        key: base64.b64encode(
            gzip.compress(
                (folder / ("aligned-" + key + ".fasta")).read_bytes(), mtime=0
            )
        ).decode("ascii")
        for key in ("aa", "codons")
    }
    return result


def tool_version(argv):
    result = subprocess.run(argv, capture_output=True, text=True, check=True)
    return re.search(r"\d+\.\d+(?:\.\d+)?", result.stdout + result.stderr)[0]


def build(repo, genus, release, revision, output, *, threads=2):
    """Build a tree and check that its input files remain unchanged."""
    from ..config import locked, source_fingerprint
    from ..repository import Repository

    repository = Repository(repo)
    output = repository.output(output)
    with locked(repository.src, shared=True):
        before = source_fingerprint(repository.src)
        metadata = repository.metadata_fingerprint()
        result = _build(
            repository.root, genus, release, revision, output, threads=threads
        )
        if (
            source_fingerprint(repository.src) != before
            or repository.metadata_fingerprint() != metadata
        ):
            output.unlink(missing_ok=True)
            raise ValueError("Tree inputs changed during processing")
        return result


def _build(repo, genus, release, revision, output, *, threads=2):
    if threads < 1 or output.exists():
        raise ValueError("Expected a positive thread count and a new output file")
    output.parent.mkdir(parents=True, exist_ok=True)
    if genus not in GENERA or not re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*", release):
        raise ValueError("Unsupported tree release")
    if not re.fullmatch("[0-9a-f]{40}", revision):
        raise ValueError("Missing source revision")
    records, metadata, stats = read_genus(repo, genus, release)
    mafft = tool_version(["mafft", "--version"])
    ft = tool_version(["FastTree", "-help"])
    date = datetime.datetime.now(datetime.timezone.utc).date().isoformat()
    with tempfile.TemporaryDirectory(prefix="orf1-") as tmp:
        folder = Path(tmp) / genus
        folder.mkdir()
        (folder / "input.fa").write_bytes(records)
        (folder / "metadata.json").write_text(json.dumps(metadata))
        run_tree(folder, threads)
        info = make(folder, stats, release, revision, date, mafft, ft)
        output.write_text(
            json.dumps(info, ensure_ascii=False, allow_nan=False), encoding="utf-8"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build one ORF1 tree")
    parser.add_argument("genus", choices=GENERA)
    parser.add_argument("release")
    parser.add_argument("revision")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(Path.cwd(), args.genus, args.release, args.revision, args.output)
