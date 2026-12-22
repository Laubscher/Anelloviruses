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
import shutil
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
    pending = [tree.root]
    while pending:
        n = pending.pop()
        pending.extend(reversed(n.clades))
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


def run_tree(folder, threads, *, translation="strict"):
    env = {k: v for k, v in os.environ.items() if k not in {"GH_TOKEN", "GITHUB_TOKEN"}}
    env["OMP_NUM_THREADS"] = str(threads)
    align_proteins(folder, threads, env, translation=translation)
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
    tree = Phylo.read(folder / "tree.nwk", "newick")
    return tree_record(tree, info, number, folder)


def tree_record(tree, info, number, folder):
    parents = [item for item, v in info.items() if v["representative"]]
    species = Counter(v["species"] for v in info.values())
    tips, pending = [], [tree.root]
    while pending:
        node = pending.pop()
        if node.clades:
            pending.extend(node.clades)
        else:
            tips.append(node.name)
    if Counter(tips) != Counter(info.keys()):
        raise ValueError(f"Unexpected leaves for {folder}")
    if (
        len(info) != number["n"]
        or len(parents) != number["r"]
        or len(species) != number["sp"]
        or dict(Counter(v["group"] for v in info.values() if "group" in v))
        != number.get("groups", {})
    ):
        raise ValueError(f"Inconsistent input counts in {folder}")
    graph, root = oriented(tree)
    ids = itertools.count(1)

    converted, opened = {}, {}
    pending = [(root, None, 0, False)]
    while pending:
        node, previous, dist, closing = pending.pop()
        neighbors = [(c, length) for c, length in graph[node].items() if c != previous]
        if closing:
            name, a = opened.pop(node)
            kids = [converted.pop(child) for child, _ in neighbors]
            children = [k for k, n in sorted(kids, key=lambda v: (v[1], v[0]["name"]))]
            for trait in ("species", "group"):
                common = {c["node_attrs"].get(trait, {}).get("value") for c in children}
                if len(common) == 1 and None not in common:
                    a[trait] = {"value": common.pop()}
            converted[node] = (
                {"name": name, "node_attrs": a, "children": children},
                sum(n for _, n in kids),
            )
            continue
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
            if "group" in x:
                a["group"] = {"value": x["group"]}
            converted[node] = {"name": key, "node_attrs": a}, 1
            continue
        name = "NODE_%05d" % next(ids)
        opened[node] = name, a
        pending.append((node, previous, dist, True))
        pending.extend(
            (child, node, dist + length, False)
            for child, length in reversed(neighbors)
        )
    tree, n = converted[root]
    return tree, species


def trait_scales(sp, groups):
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
    if groups:
        group_names = sorted(groups)
        group_colors = list(colors)
        while len(group_names) > len(group_colors):
            rgb = colorsys.hls_to_rgb((len(group_colors) * 0.618034) % 1, 0.45, 0.65)
            group_colors.append("#" + "".join(f"{round(c * 255):02x}" for c in rgb))
        scales.insert(0, {
            "key": "group",
            "title": "SCANellome group",
            "type": "categorical",
            "scale": list(zip(group_names, group_colors)),
        })
    return scales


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
    groups = number.get("groups", {})
    scales = trait_scales(sp, groups)
    review = number.get("review")
    coverage = (
        f"{number['n']} accessions from {review['database_files']} individual FASTA files are shown. "
        f"Stars mark {number['r']} of {review['released_representatives']} released representatives. "
        "ACG starts are translated as observed. X indicates an unresolved residue. "
        if review else f"This tree contains {number['n']} accessions. "
    )
    desc = (
        f"**{genus} - {release}** {coverage}"
        "Species and group labels come from the database directories. Each accession appears once, even when sequences are identical.\n\n"
        f"**Methods** MAFFT {mafft} ({strategy}) aligned ORF1 amino acids. Each aligned residue was replaced with its original codon, without the terminal stop. FastTree {ft} (GTR + CAT) inferred the tree from this nucleotide alignment, midpoint-rooted for display. Branch lengths represent substitutions per site. "
        f"[Source directory](https://github.com/Laubscher/Anelloviruses/tree/{revision}/src)."
    )
    meta = {
        "title": genus + " - " + release,
        "updated": date,
        "colorings": scales,
        "filters": (["group"] if groups else []) + ["species", "representative"],
        "panels": ["tree"],
        "display_defaults": {
            "layout": "rect",
            "color_by": "group" if groups else "species",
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
    if review:
        result["review"] = review
    if groups:
        result["groups"] = groups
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
    env = {k: v for k, v in os.environ.items() if k not in {"GH_TOKEN", "GITHUB_TOKEN"}}
    result = subprocess.run(argv, capture_output=True, text=True, check=True, env=env)
    return re.search(r"\d+\.\d+(?:\.\d+)?", result.stdout + result.stderr)[0]


def build(repo, genus, release, revision, output, *, threads=2, prepared_pair=None, rep_version=None):
    """Build a tree and check that its input files remain unchanged."""
    from ..config import locked, source_fingerprint
    from ..repository import Repository

    repository = Repository(repo)
    output = repository.output(output)
    with locked(repository.src, shared=True):
        before = source_fingerprint(repository.src)
        metadata = repository.metadata_fingerprint()
        result = _build(
            repository.root, genus, release, revision, output, threads=threads,
            prepared_pair=prepared_pair, rep_version=rep_version
        )
        if (
            source_fingerprint(repository.src) != before
            or repository.metadata_fingerprint() != metadata
        ):
            output.unlink(missing_ok=True)
            raise ValueError("Tree inputs changed during processing")
        return result


def _build(repo, genus, release, revision, output, *, threads=2, prepared_pair=None, rep_version=None):
    from . import dual_inference
    from .dual_trees import public_record
    from ..core import atomic_bytes

    if threads < 1 or output.exists():
        raise ValueError("Expected a positive thread count and a new output file")
    output.parent.mkdir(parents=True, exist_ok=True)
    if genus not in GENERA or not re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*", release):
        raise ValueError("Unsupported tree release")
    if not re.fullmatch("[0-9a-f]{40}", revision):
        raise ValueError("Missing source revision")
    records, metadata, stats = read_genus(repo, genus, release if rep_version is None else rep_version)
    if len(metadata) < 4:
        raise ValueError("Public IQ-TREE pair unavailable: at least four eligible accessions are required")
    date = datetime.datetime.now(datetime.timezone.utc).date().isoformat()
    with tempfile.TemporaryDirectory(prefix="orf1-") as tmp:
        folder = Path(tmp) / genus
        folder.mkdir()
        (folder / "input.fa").write_bytes(records)
        (folder / "metadata.json").write_text(json.dumps(metadata))
        if prepared_pair is None:
            dual_inference.infer_pair(folder, threads, translation="public")
        else:
            # Input FASTA and labels always come from the release checkout.
            pair = Path(prepared_pair).absolute()
            if not pair.is_dir() or pair.resolve() != pair:
                raise ValueError("Expected a public IQ-TREE directory without symlinks")
            names = (*dual_inference.ALIGNMENTS.values(), *dual_inference.TREES.values(), "iq.json", "align.log")
            for name in names:
                shutil.copyfile(dual_inference._checked(pair / name), folder / name)
        info = public_record(folder, stats, release, revision, date)
        atomic_bytes(output, json.dumps(info, ensure_ascii=False, allow_nan=False).encode("utf-8"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Build a public ORF1 IQ-TREE pair")
    parser.add_argument("genus", choices=GENERA)
    parser.add_argument("release")
    parser.add_argument("revision")
    parser.add_argument("output", type=Path)
    parser.add_argument("--prepared-pair", type=Path)
    args = parser.parse_args()
    build(Path.cwd(), args.genus, args.release, args.revision, args.output, prepared_pair=args.prepared_pair)
