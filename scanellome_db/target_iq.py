"""Build a read-only IQ-TREE review for the exact tips selected on a candidate."""

import argparse
from collections import Counter
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory
import unicodedata

from .candidate_actions import git, SHA
from .candidate_artifacts import REPOSITORY
from .candidate_pages import group_of, tree_inputs, validate_state
from .candidate_state import load_candidate, json_bytes, sha
from .config import GENERA, GROUPS
from .genus_overlay import species_totals
from .repository import Repository
from .tree_ignores import tree_review_sets
from .visualization import dual_inference
from .visualization.collect import canonical_fasta
from .visualization.dual_trees import candidate_record
from .visualization.render_pages import render_preview


SCHEMA = "scanellome-target-iq-v1"
FIELDS = {"schema", "request_id", "genus", "target_version", "generation",
          "expected_state_sha256", "accessions", "reason"}
PATH = re.compile(r"\.github/requests/target-iq/([A-Za-z]+)/"
                  r"([a-f0-9]{8}-[a-f0-9]{4}-4[a-f0-9]{3}-[89ab][a-f0-9]{3}-[a-f0-9]{12})\.json")


def _unique_keys(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate field in targeted IQ-TREE request")
    return obj


def read_push(repo, env):
    """The requested snapshot and the new request are from one immutable checkout."""
    head = env["GITHUB_SHA"]
    event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
    before = event.get("before", "")
    if (env.get("GITHUB_EVENT_NAME") != "push" or env.get("GITHUB_REF") != "refs/heads/dev"
            or env.get("GITHUB_REPOSITORY") != REPOSITORY
            or not SHA.fullmatch(head) or not SHA.fullmatch(before)
            or event.get("after") != head or repo.revision() != head
            or git(repo.root, "show", "-s", "--format=%P", head).decode().strip() != before):
        raise ValueError("Expected a single dev commit for a targeted IQ-TREE request")
    diff = git(repo.root, "diff", "--no-renames", "--name-status", "-z", before, head).split(b"\0")
    if len(diff) != 3 or diff[0] != b"A" or diff[2] != b"":
        raise ValueError("Commit one new targeted IQ-TREE request at a time")
    name = diff[1].decode()
    match = PATH.fullmatch(name)
    if (not match or match[1] not in GENERA.values()
            or not git(repo.root, "ls-tree", head, "--", name).startswith(b"100644 blob ")
            or int(git(repo.root, "cat-file", "-s", head + ":" + name)) > 65536):
        raise ValueError("Expected a regular targeted IQ-TREE request file")
    request = json.loads(git(repo.root, "show", head + ":" + name), object_pairs_hook=_unique_keys)
    if (not isinstance(request, dict) or request.get("genus") != match[1]
            or request.get("request_id") != match[2]):
        raise ValueError("Request does not match its path")
    return request


def selection(repo, request):
    if set(request) != FIELDS or request["schema"] != SCHEMA or request["genus"] not in GENERA.values():
        raise ValueError("Unexpected targeted IQ-TREE request")
    reason, keys = request["reason"], request["accessions"]
    if (not isinstance(reason, str) or not 1 <= len(reason) <= 500 or reason != reason.strip()
            or any(unicodedata.category(c) in ("Cc", "Cs") and c not in "\n\t" for c in reason)):
        raise ValueError("Provide a short reason for the review")
    if (not isinstance(keys, list) or not 4 <= len(keys) <= 200
            or any(not isinstance(k, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", k) for k in keys)
            or len(set(keys)) != len(keys)):
        raise ValueError("Select 4 to 200 distinct candidate tips")
    genus = request["genus"]
    bundle = load_candidate(repo, genus)
    if (not bundle or request["expected_state_sha256"] != bundle["state_sha256"]
            or request["target_version"] != bundle["state"]["target_version"]
            or type(request["generation"]) is not int or request["generation"] != bundle["state"]["generation"]):
        raise ValueError("Candidate changed. Reload its tree and select tips again.")
    validate_state(genus, bundle)
    rows, descriptor = tree_inputs(genus, bundle)
    if not descriptor:
        raise ValueError("A current candidate snapshot is required")
    single, multiple = tree_review_sets(genus, bundle, rows, repo=repo)
    held = single | multiple
    seqs, info = {}, {}
    for key in sorted(keys):
        if key in rows:
            seqs[key], tags = rows[key]
            info[key] = dict(species=tags["SPECIES"], representative=key in descriptor["representatives"],
                             published=key in descriptor["published_representatives"],
                             genotype=tags.get("GENOTYPE", "n/a"), host=tags.get("HOST", "n/a"),
                             ictv=tags.get("ICTV", "n/a"))
            if genus in GROUPS:
                info[key]["group"] = group_of(genus, tags)
        elif key in held:
            label = "Unassigned" if key in single else "Multiple species"
            seqs[key] = held[key]
            info[key] = dict(species=label, group=label, representative=False,
                             review_status="no_hit" if key in single else "multiple_species")
        else:
            raise ValueError("An accession is absent, hidden or ineligible for this candidate")
    return canonical_fasta(seqs), info, len(set(seqs.values()))


def review(folder, request, revision, info, unique, *, repo=None):
    counts = dict(n=len(info), r=sum(t["representative"] for t in info.values()),
                  unique=unique, sp=len({t["species"] for t in info.values()}),
                  groups=dict(Counter(t["group"] for t in info.values() if "group" in t)))
    report = dict(alignment="protein-x", genus=request["genus"], version=request["target_version"],
                  provenance={"revision": revision})
    record = candidate_record(folder, counts, report, datetime.now(timezone.utc).date().isoformat())
    record["species"] = species_totals(record["species"])
    if record["iqtree"].get("engine", "IQ-TREE") != "IQ-TREE":
        raise ValueError("Expected IQ-TREE results")
    record["preview"] = dict(targeted=True, label="Targeted IQ-TREE review", source_label="input.fa",
                             candidates=len(info), references=0, input_kind="candidate_sequences",
                             generation=request["generation"], reason=request["reason"],
                             no_hit_accessions=[k for k, v in info.items() if v.get("review_status") == "no_hit"],
                             multiple_species_accessions=[k for k, v in info.items() if v.get("review_status") == "multiple_species"])
    record["alignment"] = "protein-x"
    meta = record["json"]["meta"]
    meta["title"] += " - Targeted IQ-TREE review"
    meta["description"] += ". Selected tips only. This review does not change any assignments."
    pending_colors = {"Unassigned": "#d60078", "Multiple species": "#e87800"}
    for scale in meta["colorings"]:
        if scale["key"] in {"species", "group"}:
            scale["scale"] = [[key, pending_colors.get(key, color)] for key, color in scale["scale"]]
    meta["colorings"].append({"key": "genotype", "title": "Genotype", "type": "categorical"})
    pending = [record["json"]["tree"]]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
            continue
        tip = info[node["name"]]
        for key in ("review_status", "genotype", "host", "ictv"):
            if key in tip:
                node["node_attrs"][key] = {"value": tip[key]}
        status = "Other accession"
        if "review_status" in tip:
            label = "No hit" if tip["review_status"] == "no_hit" else "Multiple species"
            status = label + " - pending review"
            record["species"].pop(tip["species"], None)
        elif tip["representative"]:
            status = "Published representative" if tip["published"] else "New candidate representative"
        node["node_attrs"]["candidate_status"] = {"value": status}
    if repo is not None:
        from .backfill_samples import read_table
        from .specimen_view import display_index, enrich_specimens
        bundle = load_candidate(repo, request["genus"])
        samples = json.loads(bundle["files"].get("samples.json", b"{}"))
        enrich_specimens(record, display_index(repo.root), samples, read_table(repo.root))
    (folder / "viewer-source.zip").write_bytes((Path(__file__).parent / "visualization/viewer-source.zip").read_bytes())
    return render_preview(record, source_href="viewer-source.zip")


def build(repo, request, out, threads=4):
    fasta, info, unique = selection(repo, request)
    destination = repo.output(out)
    if destination.resolve().is_relative_to(repo.root):
        raise ValueError("Store the targeted analysis outside the checkout")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as temporary:
        folder = Path(temporary)
        (folder / "input.fa").write_bytes(fasta)
        (folder / "metadata.json").write_bytes(json_bytes(info))
        dual_inference.infer_pair(folder, threads, translation="protein-x")
        revision = repo.revision()
        page = review(folder, request, revision, info, unique, repo=repo)
        (folder / "index.html").write_text(page, encoding="utf-8")
        files = {f.name: sha(f.read_bytes()) for f in folder.iterdir() if f.is_file()}
        manifest = dict(schema="scanellome-target-iq-report-v1", source_commit=revision, request=request,
                        files=files, iqtree=json.loads((folder / "iq.json").read_bytes()))
        destination.mkdir()
        for name in files:
            (folder / name).rename(destination / name)
        (destination / "manifest.json").write_bytes(json_bytes(manifest))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)
    repo = Repository(Path.cwd())
    request = read_push(repo, os.environ)
    try:
        build(repo, request, args.out)
    except TimeoutError:
        print("Targeted analysis paused. Re-run failed jobs to reuse a matching cached checkpoint.", file=sys.stderr)
        return 75
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as out:
        out.write("request_id=" + request["request_id"] + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
