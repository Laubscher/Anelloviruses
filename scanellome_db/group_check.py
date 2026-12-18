"""Compare candidate group labels with an unpartitioned candidate tree."""

import argparse
from collections import Counter
import hashlib
from html import escape
import io
import json
import math
from pathlib import Path
import re
import tempfile

from .config import GROUPS, save_json
from .visualization.collect import canonical_fasta
from .visualization.group_review import review_groups

METHOD = "candidate-group-check-v1"
LIMIT = 12 * 1024 * 1024


def read_check(path):
    try:
        if path.is_file() and not path.is_symlink() and path.stat().st_size < LIMIT:
            value = json.loads(path.read_bytes())
            if isinstance(value, dict):
                return value
    except (ValueError, OSError, RecursionError):
        pass
    return {}


def fingerprint(genus, fasta):
    return hashlib.sha256(METHOD.encode() + b"\0" + genus.encode() + b"\0" + fasta).hexdigest()


def interpret(raw, digest, labels):
    from Bio import Phylo
    if raw.get("input_sha256") != digest:
        raise ValueError("Different candidate input")
    text = raw["newick"]
    if (not isinstance(text, str) or not 0 < len(text) < LIMIT or
            not re.fullmatch(r"[a-zA-Z0-9_:.,+()\s-]+;", text) or
            hashlib.sha256(text.encode()).hexdigest() != raw["tree_sha256"]):
        raise ValueError("Invalid tree")
    phy = Phylo.read(io.StringIO(text), "newick")
    seen, root = set(), {}
    pending = [(phy.root, root)]
    while pending:
        node, item = pending.pop()
        if node.branch_length is not None and not math.isfinite(node.branch_length):
            raise ValueError("Invalid distance")
        if node.clades:
            if node.name or len(node.clades) < 2:
                raise ValueError("Invalid branch")
            item["children"] = [{} for _ in node.clades]
            pending.extend(zip(node.clades, item["children"]))
            if node.confidence is not None:
                if not 0 <= node.confidence <= 1:
                    raise ValueError("Invalid support")
                item["node_attrs"] = {"support": node.confidence}
        else:
            if node.name in seen or node.name not in labels:
                raise ValueError("Unknown or duplicate tip")
            seen.add(node.name)
            item.update(name=node.name, node_attrs=labels[node.name])
    if seen != set(labels):
        raise ValueError("Incomplete tree")
    return review_groups(root)


def assess(genus, records, descriptor, raw):
    from .candidate_pages import group_of
    representatives = set(descriptor["representatives"])
    labels = {key: dict(group=group_of(genus, tags), species=tags["SPECIES"],
                        representative=key in representatives)
              for key, (_, tags) in records.items()}
    counts = Counter(v["group"] for v in labels.values())
    result = dict(method=METHOD, genus=genus, sequences=len(records),
                  groups=dict(counts), status="unavailable", flags=[])
    if len(set(counts) - {"NA", None}) < 3:
        result["status"] = "insufficient_groups"
        return result
    fasta = canonical_fasta({k: value[0] for k, value in records.items()})
    digest = fingerprint(genus, fasta)
    try:
        flags = interpret(raw, digest, labels)
    except Exception:
        return result
    result.update(status="assessed", input_sha256=digest, tree_sha256=raw["tree_sha256"],
                  newick=raw["newick"], flags=flags)
    return result


def table(report):
    def safe(value):
        value = " ".join(str(value).split())
        return "'" + value if value.startswith(("=", "+", "-", "@")) else value
    rows = ["status\taccession\tspecies\tassigned_group\tsurrounding_group\trepresentative\tclade_support"]
    for flag in report["flags"]:
        reps = set(flag["representatives"])
        for name in flag["accessions"]:
            row = ("review", name, flag["species"], flag["group"], flag["neighbour"],
                   "yes" if name in reps else "no", flag["support"] if flag["support"] is not None else "")
            rows.append("\t".join(map(safe, row)))
    if len(rows) == 1:
        rows.append(("no_flag" if report["status"] == "assessed" else report["status"]) + "\t" * 6)
    return ("\n".join(rows) + "\n").encode()


def notice(report):
    prefix = escape(report["genus"].lower()) + "/group_review."
    if report["status"] != "assessed":
        reason = ("At least three named groups are required." if report["status"] == "insufficient_groups"
                  else "No matching whole-genus tree was available.")
        return ('<section class="notice" id="group-check">Cross-group check not assessed. ' + reason +
                ' <a download href="' + prefix + 'tsv">Review TSV</a> - <a download href="' +
                prefix + 'json">Report JSON</a></section>')
    parts = ['<section class="notice" id="group-check"><strong>Cross-group check</strong> - ',
             str(report["sequences"]), ' tips in the whole-genus tree. ']
    if not report["flags"]:
        parts.append("No whole-species conflict detected. This check does not assess recombination.")
    for flag in report["flags"]:
        parts.append("<p><strong>Review " + escape(flag["species"]) + "</strong> - " +
                     str(len(flag["accessions"])) + " accession(s) assigned to " + escape(flag["group"]) +
                     " cluster within " + escape(flag["neighbour"]) + ". ")
        if flag["representatives"]:
            parts.append("Representatives - " + escape(", ".join(flag["representatives"][:10])) +
                         (" and more" if len(flag["representatives"]) > 10 else "") + ". ")
        parts.append("Check the full tree before changing any labels.</p>")
    parts.append('<details><summary>How this is checked</summary><p>One tree contains all retained candidate tips before grouping. A flag requires a whole species nested in another group and a clean split for the rest of the assigned group. This conservative check can miss mixed or scattered lineages. It does not identify the cause of a conflict or change any labels.</p></details>')
    parts.append('<a download href="' + prefix + 'tsv">Review TSV</a> - <a download href="' +
                 prefix + 'json">Report with Newick tree</a></section>')
    return "".join(parts)


def compute(repo, folder, genus, previous, threads):
    from .visualization.candidate import _inspect
    from .visualization.trees import run_tree
    report, (fasta, labels, _, _) = _inspect(repo, folder, alignment="protein-x")
    if not report["ready"] or report["scope"] != "candidate_sequences":
        raise ValueError("No validated whole-genus input")
    if len(set(report["groups"]) - {"NA"}) < 3:
        return None
    digest = fingerprint(genus, fasta)
    try:
        interpret(previous, digest, labels)
        print(genus + " - reusing matching whole-genus tree", flush=True)
        return {key: previous[key] for key in ("input_sha256", "tree_sha256", "newick")}
    except Exception:
        pass
    print(genus + " - checking groups across " + str(len(labels)) + " tips", flush=True)
    with tempfile.TemporaryDirectory(prefix="candidate-group-check-") as name:
        work = Path(name)
        (work / "input.fa").write_bytes(fasta)
        run_tree(work, threads, translation="protein-x")
        tree = (work / "tree.nwk").read_text().strip()
    raw = dict(input_sha256=digest, tree_sha256=hashlib.sha256(tree.encode()).hexdigest(), newick=tree)
    flags = interpret(raw, digest, labels)
    print(genus + " - " + str(len(flags)) + " whole-species conflict(s)", flush=True)
    return raw


def main():
    from .candidate_trees import discover
    parser = argparse.ArgumentParser()
    for name in ("input", "repo", "out", "previous"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    for genus, version, folder in discover(args.input):
        if genus not in GROUPS:
            continue
        try:
            prior = read_check(args.previous / "candidates" / genus.lower() / "group_review.json")
            raw = compute(args.repo, folder, genus, prior, 2)
            if raw:
                save_json(args.out / (genus + "_" + version) / "group_review.json", raw)
        except Exception as exc:
            print(genus + " - cross-group check unavailable (" + type(exc).__name__ + ")", flush=True)


if __name__ == "__main__":
    main()
