"""Validate and present independent NT and AA topologies on shared tips."""

import base64
from collections import Counter
from copy import deepcopy
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import re
import zlib

from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

from ..iq_engine import _check_tree
from ..tree_splits import annotate
from .dual_inference import ALIGNMENTS, MODELS, SEED, TREES
from .trees import trait_scales, tree_record


FASTTREE_MODELS = {"nt": "GTR+CAT", "aa": "LG+CAT"}
_HASH = re.compile(r"[a-f0-9]{64}")
_ALIGNMENT_KEYS = {"nt": "codons", "aa": "aa"}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _valid_digest(value):
    return isinstance(value, str) and bool(_HASH.fullmatch(value))


def _verify_alignment(encoded, digest, names):
    try:
        data = gzip.decompress(base64.b64decode(encoded, validate=True))
    except (OSError, EOFError, ValueError, TypeError, zlib.error) as error:
        raise ValueError("Unreadable paired alignment") from error
    if _sha(data) != digest:
        raise ValueError("paired alignment checksum mismatch")
    seen, lengths = set(), set()
    for key, sequence in SimpleFastaParser(io.StringIO(data.decode("ascii"))):
        if key in seen or not sequence:
            raise ValueError("Duplicate or empty paired alignment row")
        seen.add(key)
        lengths.add(len(sequence))
    if seen != names or len(lengths) != 1:
        raise ValueError("paired alignment does not match the tree tips")
    return lengths.pop()


def _check_fasttree(text, names):
    tree = Phylo.read(io.StringIO(text), "newick")
    tips = Counter()
    pending = [tree.root]
    while pending:
        node = pending.pop()
        if node is not tree.root:
            length = node.branch_length
            if length is None or not math.isfinite(length) or length < 0:
                raise ValueError("Invalid FastTree branch length")
        if not node.clades:
            tips[node.name] += 1
            continue
        if len(node.clades) < 2 or node.name is not None:
            raise ValueError("Invalid FastTree internal node or support")
        support = node.confidence
        if support is not None:
            if node is tree.root or not 0 <= support <= 1:
                raise ValueError("Invalid FastTree local support")
        elif node is not tree.root:
            # FastTree groups identical tips without inventing a support value.
            if any(c.clades or c.branch_length != 0 for c in node.clades):
                raise ValueError("Missing FastTree local support")
        pending.extend(node.clades)
    if tips != Counter(names):
        raise ValueError("FastTree tips differ from the input")


def validate_pair(iqtree, nt_newick, aa_newick, tip_names, *, fasta=None, public=False):
    """Require both original trees, matching tips, settings and content digests."""
    policies = ("public",) if public else ("protein-x", "strict")
    if not isinstance(iqtree, dict):
        raise ValueError("Invalid tree pair settings")
    engine = iqtree.get("engine", "IQ-TREE")
    fasttree = engine == "FastTree"
    if engine not in ("IQ-TREE", "FastTree") or (public and fasttree):
        raise ValueError("Invalid tree engine for this publication")
    settings = {"seed": SEED, "sh_alrt": 1000, "ufboot": 1000}
    if fasttree:
        valid = settings.keys().isdisjoint(iqtree)
    else:
        valid = all(type(iqtree.get(k)) is int and iqtree[k] == v for k, v in settings.items())
    if (not valid or iqtree.get("models") != (FASTTREE_MODELS if fasttree else MODELS)
            or not isinstance(iqtree.get("version"), str)
            or not re.fullmatch(r"2(?:\.\d+)+", iqtree["version"])
            or not isinstance(iqtree.get("mafft"), str) or not iqtree["mafft"].strip()
            or iqtree.get("translation") not in policies
            or not _valid_digest(iqtree.get("input_sha256"))):
        raise ValueError(f"Invalid {engine} pair settings")
    for field in ("alignment_sha256", "tree_sha256"):
        hashes = iqtree.get(field)
        if (not isinstance(hashes, dict) or hashes.keys() != MODELS.keys()
                or not all(map(_valid_digest, hashes.values()))):
            raise ValueError("Incomplete tree pair checksums")
    tips = list(tip_names)
    names = set(tips)
    if len(tips) != len(names) or len(tips) < 4:
        raise ValueError("Expected at least four distinct tree tips")
    for key, text in (("nt", nt_newick), ("aa", aa_newick)):
        if (not isinstance(text, str) or len(text) > 12_000_000
                or not re.fullmatch(r"[a-zA-Z0-9_:.(),/+\s-]+;", text.strip(), re.ASCII)
                or _sha(text.strip().encode("ascii")) != iqtree["tree_sha256"][key]):
            raise ValueError("Invalid tree Newick or checksum for " + key)
        if fasttree:
            _check_fasttree(text, tips)
        else:
            _check_tree(io.StringIO(text), tips)
    if fasta is not None:
        if not isinstance(fasta, dict) or set(fasta) != {"aa", "codons"}:
            raise ValueError("Missing paired alignments")
        widths = {k: _verify_alignment(fasta[label], iqtree["alignment_sha256"][k], names)
                  for k, label in _ALIGNMENT_KEYS.items()}
        if widths["nt"] != 3 * widths["aa"]:
            raise ValueError("Codon and amino acid alignment lengths do not agree")


def _rooted(text, info, counts, genus, *, fasttree=False):
    root, species = tree_record(Phylo.read(io.StringIO(text), "newick"), info, counts, genus)
    # Attach support by unrooted split. The midpoint root may reverse an edge.
    annotate(text, dict.fromkeys(info, "NA"), root, fasttree=fasttree)
    return root, species


def candidate_record(folder, stats, report, date):
    """Build the candidate base record from verified paired job files."""
    expected = "protein-x" if report["alignment"] == "protein-x" else "strict"
    return _pair_record(Path(folder), stats, report["genus"], report["version"],
                        report["provenance"]["revision"], date, expected)


def public_record(folder, stats, release, revision, date):
    """Verify the public alignment against the freshly collected release inputs."""
    from ..core import read_fasta
    from .dual_inference import _check_projection

    folder = Path(folder)
    _check_projection(folder, dict(read_fasta(folder / "input.fa")), "public")
    record = _pair_record(folder, stats, folder.name, release, revision, date, "public")
    review = stats["review"]
    record["json"]["meta"]["description"] = (
        f"**{folder.name} - {release}** {stats['n']} of {review['database_files']} accessions "
        f"and {stats['r']} of {review['released_representatives']} released representatives are shown. "
        "Species and group labels come from the database directories.\n\n"
        f"**Methods** MAFFT {record['aligner']} ({record['method']}) aligned translated ORF1 proteins. "
        "ACG starts were translated as observed. X indicates an unresolved residue. "
        "Aligned residues were projected to original codons without terminal stops. "
        f"IQ-TREE {record['iqtree']['version']} - NT ({MODELS['nt']}). "
        "Nucleotide and protein trees were inferred independently with 1,000 SH-aLRT and "
        "1,000 ultrafast bootstrap replicates. Trees are midpoint-rooted for display. "
        f"[Source directory](https://github.com/Laubscher/Anelloviruses/tree/{revision}/src)."
    )
    return record


def _pair_record(folder, stats, genus, release, revision, date, expected):
    info = json.loads((folder / "metadata.json").read_bytes())
    iq = json.loads((folder / "iq.json").read_bytes())
    public = expected == "public"
    if (not isinstance(iq, dict) or iq.get("input_sha256") != _sha((folder / "input.fa").read_bytes())
            or iq.get("translation") != expected):
        raise ValueError("Tree input or translation policy changed")
    trees = {k: (folder / name).read_text(encoding="ascii").strip() for k, name in TREES.items()}
    fasta = {
        _ALIGNMENT_KEYS[k]: base64.b64encode(gzip.compress((folder / name).read_bytes(), mtime=0)).decode("ascii")
        for k, name in ALIGNMENTS.items()
    }
    validate_pair(iq, trees["nt"], trees["aa"], info, fasta=fasta, public=public)
    fasttree = iq.get("engine") == "FastTree"
    method = f"FastTree {iq['version']}" if fasttree else "IQ-TREE 2"
    root, species = _rooted(trees["nt"], info, stats, genus, fasttree=fasttree)
    groups = stats.get("groups", {})
    log = (folder / "align.log").read_text(encoding="utf-8", errors="replace")
    strategy = re.search(r"Strategy:\s*(\S+)", log)
    meta = dict(title=f"{genus} - {release}", updated=date,
                colorings=trait_scales(species, groups),
                filters=(["group"] if groups else []) + ["species", "representative"],
                panels=["tree"], scanellome={"lifecycle": "public" if public else "candidate"},
                display_defaults=dict(layout="rect", color_by="group" if groups else "species",
                                      distance_measure="div", language="en"),
                description=f"{method} - NT ({iq['models']['nt']})")
    record = dict(name=genus, version=release, repVersion=stats.get("rep_version", release),
                  revision=revision, n=stats["n"], r=stats["r"],
                  species=dict(species), unique=stats["unique"], method=strategy[1] if strategy else "--auto",
                  aligner=iq["mafft"], iqtree=iq, newick=trees["nt"], aa_newick=trees["aa"], fasta=fasta,
                  json={"version": "v2", "meta": meta, "tree": root})
    if groups:
        record["groups"] = groups
    if stats.get("review"):
        record["review"] = stats["review"]
    return record


def _nodes(root):
    pending = [root]
    while pending:
        node = pending.pop()
        yield node
        pending.extend(node.get("children", ()))


def companion(record):
    """Build the AA view from its own branch lengths, splits and supports.

    Tip annotations come from the enriched nucleotide view. Internal-node
    identities, distances and supports must never be carried between topologies.
    """
    source = record["json"]
    tips, info = {}, {}
    for node in _nodes(source["tree"]):
        if node.get("children"):
            continue
        key, attrs = node["name"], node["node_attrs"]
        if key in tips:
            raise ValueError("Duplicate display tip")
        tips[key] = attrs
        info[key] = dict(species=attrs["species"]["value"],
                         representative=attrs["representative"]["value"] == "Representative")
        if "group" in attrs:
            info[key]["group"] = attrs["group"]["value"]
    nt, aa, iq = record["newick"], record["aa_newick"], record["iqtree"]
    public = source["meta"].get("scanellome", {}).get("lifecycle") == "public"
    validate_pair(iq, nt, aa, tips, fasta=record.get("fasta"), public=public)
    counts = dict(n=record["n"], r=record["r"], sp=len({r["species"] for r in info.values()}),
                  groups=Counter(r["group"] for r in info.values() if "group" in r))
    root, _ = _rooted(aa, info, counts, record["name"], fasttree=iq.get("engine") == "FastTree")
    for node in reversed(list(_nodes(root))):
        attrs = node["node_attrs"]
        if node.get("children"):
            values = {child["node_attrs"].get("group_review", {}).get("value") for child in node["children"]}
            if len(values) == 1 and None not in values:
                attrs["group_review"] = {"value": values.pop()}
        else:
            for key, value in tips[node["name"]].items():
                if key not in {"div", "support", "sh_alrt", "ufboot", "sh_like"}:
                    attrs[key] = deepcopy(value)
    description = source["meta"].get("description", "").replace(
        f"NT ({iq['models']['nt']})", f"AA ({iq['models']['aa']})")
    return dict(tree=root, description=description, newick=aa)
