"""Review group labels independently on full candidate nucleotide and amino acid trees."""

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

LEGACY_METHOD = "candidate-group-check-v1"
METHOD = "candidate-group-check-iqtree-v2"
FASTTREE_METHOD = "candidate-group-check-fasttree-v2"
PAIR_FIELDS = ("iqtree", "aa_newick", "aa_tree_sha256")
TREE_FIELDS = ("input_sha256", "tree_sha256", "newick", *PAIR_FIELDS)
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
    # Stable input identity for pre-existing reports; the inference method is checked separately.
    return hashlib.sha256(LEGACY_METHOD.encode() + b"\0" + genus.encode() + b"\0" + fasta).hexdigest()


def _labelled_tree(root, held):
    """Suppress unassigned leaves only in the diagnostic copy used by review_groups."""
    pending = [(root, False)]
    while pending:
        item, closing = pending.pop()
        if not item.get("children"):
            if item["name"] in held:
                item.clear()
        elif closing:
            kept = [child for child in item["children"] if child]
            if len(kept) == 1:
                item.clear()
                item.update(kept[0])
            elif kept:
                item["children"] = kept
            else:
                item.clear()
        else:
            pending.append((item, True))
            pending.extend((child, False) for child in item["children"])
    return root


def _flags(text, labels, held, topology=None, *, fasttree=False):
    from Bio import Phylo
    phy = Phylo.read(io.StringIO(text), "newick")
    seen, root = set(), {}
    pending = [(phy.root, root)]
    while pending:
        node, item = pending.pop()
        if node.branch_length is not None and not math.isfinite(node.branch_length):
            raise ValueError("Invalid distance")
        if node.clades:
            if (node.name and not topology) or len(node.clades) < 2:
                raise ValueError("Invalid branch")
            item["children"] = [{} for _ in node.clades]
            pending.extend(zip(node.clades, item["children"]))
            if not topology and node.confidence is not None:
                if not 0 <= node.confidence <= 1:
                    raise ValueError("Invalid support")
                item["node_attrs"] = {"support": node.confidence}
        else:
            if node.name in seen or (node.name not in labels and node.name not in held):
                raise ValueError("Unknown or duplicate tip")
            seen.add(node.name)
            item.update(name=node.name, node_attrs=labels.get(node.name, {}))
    if seen != set(labels) | held:
        raise ValueError("Incomplete tree")
    flags = review_groups(_labelled_tree(root, held) if held else root)
    if topology and flags:
        from .tree_splits import annotate

        # A pending leaf is omitted from the label check. Never transfer support
        # from the pruned view unless the exact split exists in the original tree.
        taxa = {row["species"] for row in flags}
        memberships = {key: tags["species"] if tags["species"] in taxa else "NA"
                       for key, tags in labels.items()}
        memberships.update(dict.fromkeys(held, "NA"))
        supports = {row["group"]: row for row in annotate(text, memberships, fasttree=fasttree)}
        for row in flags:
            split = supports.get(row["species"], {})
            row["topology"] = topology
            if fasttree:
                row["sh_like"] = split.get("sh_like")
            else:
                row.update(sh_alrt=split.get("sh_alrt"), ufboot=split.get("ufboot"))
    return flags


def _check_text(text, checksum, *, paired):
    if (not isinstance(text, str) or not 0 < len(text) < LIMIT
            or not re.fullmatch(r"[a-zA-Z0-9_:.,/+()\s-]+;", text)
            or (not paired and "/" in text)
            or hashlib.sha256(text.encode()).hexdigest() != checksum):
        raise ValueError("Invalid tree")


def _paired(raw):
    return raw.get("method") in (METHOD, FASTTREE_METHOD) or any(key in raw for key in PAIR_FIELDS)


def interpret(raw, digest, labels, held=(), *, fasta=None):
    held = set(held)
    if not held.isdisjoint(labels):
        raise ValueError("Review accession already assigned")
    if raw.get("input_sha256") != digest:
        raise ValueError("Different candidate input")
    paired = _paired(raw)
    _check_text(raw["newick"], raw["tree_sha256"], paired=paired)
    if not paired:
        if raw.get("method", LEGACY_METHOD) != LEGACY_METHOD:
            raise ValueError("Unknown group check method")
        return _flags(raw["newick"], labels, held)

    from .visualization.dual_trees import validate_pair
    _check_text(raw["aa_newick"], raw["aa_tree_sha256"], paired=True)
    iq = raw["iqtree"]
    if not isinstance(iq, dict):
        raise ValueError("Invalid whole-genus tree manifest")
    fasttree = iq.get("engine") == "FastTree"
    if raw.get("method", METHOD) != (FASTTREE_METHOD if fasttree else METHOD):
        raise ValueError("Unexpected paired group check method")
    if fasta is not None and iq.get("input_sha256") != hashlib.sha256(fasta).hexdigest():
        raise ValueError("Different whole-genus tree input")
    if iq.get("translation") != "protein-x":
        raise ValueError("Unexpected whole-genus translation")
    validate_pair(iq, raw["newick"], raw["aa_newick"], set(labels) | held)
    return (_flags(raw["newick"], labels, held, "nt", fasttree=fasttree) +
            _flags(raw["aa_newick"], labels, held, "aa", fasttree=fasttree))


def assess(genus, records, descriptor, raw, extras=None, multiple=None):
    no_hits, multiple = extras or {}, multiple or {}
    if not no_hits.keys().isdisjoint(multiple):
        raise ValueError("Conflicting review statuses")
    extras = no_hits | multiple
    from .candidate_pages import group_of
    representatives = set(descriptor["representatives"])
    labels = {key: dict(group=group_of(genus, tags), species=tags["SPECIES"],
                        representative=key in representatives)
              for key, (_, tags) in records.items()}
    counts = Counter(v["group"] for v in labels.values())
    result = dict(method=FASTTREE_METHOD, genus=genus, sequences=len(records),
                  groups=dict(counts), status="unavailable", flags=[])
    if not extras and len(set(counts) - {"NA", None}) < 3:
        result["status"] = "insufficient_groups"
        return result
    if no_hits:
        result["no_hit_accessions"] = sorted(no_hits)
    if multiple:
        result["multiple_species_accessions"] = sorted(multiple)
    fasta = canonical_fasta({k: value[0] for k, value in records.items()} | extras)
    digest = fingerprint(genus, fasta)
    try:
        flags = interpret(raw, digest, labels, extras, fasta=fasta)
    except Exception:
        return result
    if _paired(raw):
        result["method"] = raw.get("method", METHOD)
        result.update({key: raw[key] for key in PAIR_FIELDS})
    else:
        result["method"] = LEGACY_METHOD
    result.update(status="assessed", input_sha256=digest, tree_sha256=raw["tree_sha256"],
                  newick=raw["newick"], flags=flags)
    return result


def table(report):
    def safe(value):
        value = " ".join(str(value).split())
        return "'" + value if value.startswith(("=", "+", "-", "@")) else value
    paired = "iqtree" in report
    header = ["status", "accession", "species", "assigned_group", "surrounding_group", "representative"]
    if paired:
        fields = ("sh_like",) if report["method"] == FASTTREE_METHOD else ("sh_alrt", "ufboot")
        header += ["topology"] + [key if key == "sh_like" else key + "_pct" for key in fields]
    else:
        header.append("clade_support")
    rows = ["\t".join(header)]
    for flag in report["flags"]:
        reps = set(flag["representatives"])
        for name in flag["accessions"]:
            row = ["review", name, flag["species"], flag["group"], flag["neighbour"],
                   "yes" if name in reps else "no"]
            if paired:
                row.append(flag["topology"])
                row.extend(flag[key] for key in fields)
            else:
                row.append(flag["support"])
            rows.append("\t".join(safe(value) if value is not None else "" for value in row))
    if paired:
        for topology in ("nt", "aa"):
            if not any(row["topology"] == topology for row in report["flags"]):
                rows.append("no_flag" + "\t" * 6 + topology + "\t" * len(fields))
    elif len(rows) == 1:
        rows.append(("no_flag" if report["status"] == "assessed" else report["status"]) + "\t" * 6)
    return ("\n".join(rows) + "\n").encode()


def notice(report, *, whole_tree=False):
    prefix = escape(report["genus"].lower()) + "/group_review."
    if report["status"] != "assessed":
        reason = ("At least three named groups are required." if report["status"] == "insufficient_groups"
                  else "No matching whole-genus tree was available.")
        return ('<section class="notice" id="group-check">Cross-group check not assessed. ' + reason +
                ' <a download href="' + prefix + 'tsv">Review TSV</a> - <a download href="' +
                prefix + 'json">Report JSON</a></section>')
    parts = ['<section class="notice" id="group-check">']
    if whole_tree:
        parts.append('<strong><a href="' + escape(report["genus"].lower()) + '-whole.html">Open full tree</a></strong> - ')
    else:
        parts.append('Interactive full tree unavailable. ')
    held = len(report.get("no_hit_accessions", [])) + len(report.get("multiple_species_accessions", []))
    if held:
        parts.append(f'{report["sequences"]} candidates + {held} pending review - ')
    else:
        parts.append(str(report["sequences"]) + ' tips - ')
    export = "Legacy report with one Newick tree"
    if "iqtree" in report:
        export = "Report with both Newick trees"
        engine = "FastTree" if report["method"] == FASTTREE_METHOD else "IQ-TREE"
        parts.append(f"{engine} group alerts by topology (NT and AA) - ")
    parts.append('<a download href="' + prefix + 'tsv">Review TSV</a> - <a download href="' +
                 prefix + 'json">' + export + '</a></section>')
    return "".join(parts)


def whole_inputs(repo, folder, genus):
    """Build the same accession-only input for both analyses, including pending tips."""
    from .visualization.candidate import _inspect
    report, (fasta, labels, _, _) = _inspect(repo, folder, alignment="protein-x")
    if (not report["ready"] or report["scope"] != "candidate_sequences"
            or report.get("genus", genus) != genus):
        raise ValueError("No validated whole-genus input")
    from .candidate_state import load_candidate
    from .core import records
    from .tree_ignores import tree_review_sets

    bundle = load_candidate(repo, genus) if repo is not None else None
    no_hits, multiple = tree_review_sets(genus, bundle, labels, repo=repo)
    extras = no_hits | multiple
    if extras:
        snapshot = report["provenance"]["candidate_tree"]
        if snapshot["sha256"] != bundle["state"]["all_sequences_sha256"]:
            raise ValueError("Review ledger and candidate input refer to different snapshots")
        fasta = canonical_fasta(dict(records(fasta.decode("ascii"))) | extras)
    if len(labels) + len(extras) < 4 or (not extras and len(set(report["groups"]) - {"NA"}) < 3):
        return None
    return fasta, labels, extras


def pair_from_work(work, genus, fasta, labels, extras):
    """Read both completed trees. Refuse a mixed, partial or mismatched pair."""
    work = Path(work)
    nt, aa = ((work / name).read_text().strip() for name in ("tree.nwk", "tree-aa.nwk"))
    iq = json.loads((work / "iq.json").read_bytes())
    method = FASTTREE_METHOD if iq.get("engine") == "FastTree" else METHOD
    raw = dict(method=method, input_sha256=fingerprint(genus, fasta), iqtree=iq,
               newick=nt, tree_sha256=hashlib.sha256(nt.encode()).hexdigest(),
               aa_newick=aa, aa_tree_sha256=hashlib.sha256(aa.encode()).hexdigest())
    flags = interpret(raw, raw["input_sha256"], labels, extras, fasta=fasta)
    counts = Counter(row["topology"] for row in flags)
    print(f"{genus} - species conflicts: NT {counts['nt']}, AA {counts['aa']}", flush=True)
    return raw


def compute(repo, folder, genus, previous, threads):
    from .visualization.fast_pair import infer_pair

    inputs = whole_inputs(repo, folder, genus)
    if inputs is None:
        return None
    fasta, labels, extras = inputs
    if previous.get("method") == FASTTREE_METHOD:
        try:
            interpret(previous, fingerprint(genus, fasta), labels, extras, fasta=fasta)
        except Exception:
            pass
        else:
            print(genus + " - reusing matching whole-genus FastTree pair", flush=True)
            return {key: previous[key] for key in ("method", *TREE_FIELDS)}
    print(genus + " - checking groups across " + str(len(labels) + len(extras)) + " tips", flush=True)
    with tempfile.TemporaryDirectory(prefix="candidate-group-check-") as name:
        work = Path(name)
        (work / "input.fa").write_bytes(fasta)
        infer_pair(work, threads, translation="protein-x")
        return pair_from_work(work, genus, fasta, labels, extras)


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
