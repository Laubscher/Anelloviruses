"""Independent likelihood trees for one immutable SCANellome Database candidate."""
import argparse
from collections import Counter
from dataclasses import dataclass
import hashlib
import io
import json
import os
from pathlib import Path
import re

from Bio import Phylo

from .candidate_pages import tree_inputs, validate_state, group_of
from .candidate_state import load_candidate
from .config import GROUPS, select_genera
from .core import atomic_bytes
from .iq_engine import infer, _check_tree, arguments
from .tree_splits import annotate
from .visualization.collect import canonical_fasta
from .visualization.trees import tree_record

SCOPES = ("all", "representatives")
MODELS = {"nt": "GTR+F+G4", "aa": "LG+F+G4"}
SEED = 20261219
SCHEMA = "scanellome-iqtree-v1"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def encoded(data):
    return (json.dumps(data, ensure_ascii=True, separators=(",", ":")) + "\n").encode()


@dataclass
class Snapshot:
    genus: str
    digest: str
    state: dict
    records: dict
    representatives: set

    @classmethod
    def read(cls, repo, name):
        values = select_genera([name], include_unclassified=False)
        if len(values) != 1:
            raise ValueError("Select one candidate genus")
        genus, = values
        bundle = load_candidate(repo, genus)
        if not bundle:
            raise ValueError("No candidate for " + genus)
        validate_state(genus, bundle)
        records, descriptor = tree_inputs(genus, bundle)
        if descriptor is None:
            return cls(genus, bundle["state_sha256"], bundle["state"], records, set(records))
        reps = set(descriptor["representatives"]).intersection(records)
        return cls(genus, bundle["state_sha256"], bundle["state"], records, reps)

    def subset(self, scope):
        if scope not in SCOPES:
            raise ValueError("Invalid tree scope")
        if scope == "all":
            if "all_sequences_sha256" not in self.state:
                raise ValueError("Legacy candidate. Refresh the candidate or choose representatives.")
            return self.records
        return {k: self.records[k] for k in sorted(self.representatives)}

    def input(self, scope):
        return canonical_fasta({k: row[0] for k, row in self.subset(scope).items()})

    def provenance(self, scope, molecule):
        return dict(schema=SCHEMA, genus=self.genus, state_sha256=self.digest, scope=scope,
                    molecule=molecule, model=MODELS[molecule], seed=SEED,
                    input_sha256=sha(self.input(scope)))


def dataset(snap, result):
    scope, molecule = result["scope"], result["molecule"]
    if (molecule not in MODELS or scope not in SCOPES or
            any(result.get(k) != v for k, v in snap.provenance(scope, molecule).items())):
        raise ValueError("Different IQ-TREE candidate or settings")
    settings = result.get("settings", {})
    argv = settings.get("argv", [])
    if (not isinstance(argv, list) or len(argv) < 8 or not re.fullmatch(r"[1-9][0-9]{0,5}", str(argv[7]))
            or argv != arguments(molecule, int(argv[7]), SEED)
            or not re.fullmatch("[0-9a-f]{64}", result.get("alignment_sha256", ""))
            or settings.get("input_sha256") != result["input_sha256"]
            or settings.get("method") != "mafft-auto-protein-x-v1"
            or not re.search(r"IQ-TREE.*version 2\.", settings.get("iqtree", ""))
            or not settings.get("mafft")):
        raise ValueError("Unexpected IQ-TREE settings or alignment provenance")
    text = result["newick"]
    if (not isinstance(text, str) or not 0 < len(text) <= 12_000_000 or
            not re.fullmatch(r"[a-zA-Z0-9_:.(),/+\s-]+;", text) or
            sha(text.encode()) != result.get("tree_sha256")):
        raise ValueError("Unexpected or damaged Newick tree")
    rows = snap.subset(scope)
    _check_tree(io.StringIO(text), list(rows))
    labels = {k: (group_of(snap.genus, tags) if snap.genus in GROUPS else "NA")
              for k, (_, tags) in rows.items()}
    info = {k: dict(group=labels[k], representative=k in snap.representatives,
                    species=tags["SPECIES"]) for k, (_, tags) in rows.items()}
    counts = dict(n=len(rows), r=len(snap.representatives), groups=dict(Counter(labels.values())),
                  sp=len({v["species"] for v in info.values()}))
    tree = Phylo.read(io.StringIO(text), "newick")
    root, _ = tree_record(tree, info, counts, snap.genus)
    groups = annotate(text, labels, root)
    return dict(scope=scope, molecule=molecule, model=MODELS[molecule], seed=SEED,
                tree=root, newick=text, groups=groups)


def render(snap, results):
    datasets = []
    seen = set()
    for row in sorted(results, key=lambda r: (r["molecule"] != "nt", r["scope"])):
        key = row["scope"], row["molecule"]
        if key in seen:
            raise ValueError("Duplicate tree in comparison")
        datasets.append(dataset(snap, row))
        seen.add(key)
    if not datasets:
        raise ValueError("No complete trees")
    data = dict(genus=snap.genus, version=snap.state["target_version"],
                generation=snap.state["generation"], state_sha256=snap.digest, datasets=datasets)
    html = Path(__file__).with_name("iq_view.html").read_bytes()
    if html.count(b"@@PAYLOAD@@") != 1:
        raise ValueError("Invalid tree viewer")
    return html.replace(b"@@PAYLOAD@@", encoded(data).replace(b"<", b"\\u003c"))


def keyname(row):
    return row["scope"] + "-" + row["molecule"]


def run(snap, scope, molecule, root, seconds, threads):
    # Keep the tree search blind to taxonomy. Supply only accessions and nucleotides.
    work = Path(root).absolute() / snap.digest / f"{scope}-{molecule}"
    work.mkdir(parents=True, exist_ok=True)
    if work.resolve() != work:
        raise ValueError("Unexpected workspace symlink")
    source = work / "input.fa"
    raw = snap.input(scope)
    if source.is_symlink() or (source.exists() and source.read_bytes() != raw):
        raise ValueError("Inconsistent candidate input")
    if not source.exists():
        atomic_bytes(source, raw)
    print(f"{snap.genus} {scope} {molecule} - {len(snap.subset(scope))} tips", flush=True)
    if not infer(work, molecule=molecule, threads=threads, seed=SEED, seconds=seconds):
        return None
    newick = (work / "ml.treefile").read_text().strip()
    manifest = json.loads((work / "iq-state.json").read_bytes())
    return dict(**snap.provenance(scope, molecule), newick=newick,
                tree_sha256=sha(newick.encode()), alignment_sha256=manifest["alignment"],
                settings=manifest["settings"])


def plan(pages, snap, row):
    """Merge only the same published generation, preserving the other completed runs."""
    directory = Path(pages) / "candidates"
    slug = snap.genus.lower()
    target = directory / "iqtree" / slug
    if target.resolve() != target.absolute() or (directory / "catalog.json").is_symlink():
        raise ValueError("Unexpected Pages symlink")
    from .candidate_pages import SCHEMA as catalog_schema
    from .config import GENERA
    data = json.loads((directory / "catalog.json").read_bytes())
    catalog = data["genera"]
    if data.get("schema") != catalog_schema or any(k not in GENERA.values() for k in catalog):
        raise ValueError("Unexpected candidate catalog")
    if catalog.get(snap.genus, {}).get("state_sha256") != snap.digest:
        raise ValueError("Publish the matching candidate snapshot before its IQ-TREE analysis")
    archive = target / "results.json"
    if archive.is_symlink():
        raise ValueError("Unexpected IQ-TREE archive symlink")
    saved = json.loads(archive.read_bytes()) if archive.exists() else {}
    items = {}
    if saved.get("state_sha256") == snap.digest:
        for entry in saved["results"]:
            items[keyname(entry)] = entry
    items[keyname(row)] = row
    results = [items[k] for k in sorted(items)]
    prefix = f"candidates/iqtree/{slug}/"
    files = {
        prefix + "index.html": render(snap, results),
        prefix + "results.json": encoded(dict(state_sha256=snap.digest, results=results)),
        prefix + "snapshot.txt": (snap.digest + "\n").encode(),
    }
    from .candidate_pages import render_catalog
    from .iq_links import attach
    page = directory / (slug + ".html")
    if snap.genus in GROUPS:
        if page.is_symlink():
            raise ValueError("Unexpected candidate group symlink")
        if page.is_file():
            files["candidates/" + page.name] = page.read_bytes()
    index = directory / "index.html"
    if index.is_symlink():
        raise ValueError("Unexpected candidate index symlink")
    files["candidates/index.html"] = (index.read_bytes() if index.is_file() else
                                     render_catalog(catalog, pages=pages).encode())
    attach(pages, files, catalog=catalog, publishing=snap.genus)
    return files


def publish(repo, snap, row):
    from .candidate_actions import git_credentials
    from .publication import GitHub, Publisher
    token = os.environ.get("GH_TOKEN")
    if not token or os.environ.get("GITHUB_REF") != "refs/heads/dev":
        raise ValueError("Publishing requires a trusted dev workflow")
    service = Publisher(repo)

    def verify(_pages=None):
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
        raw = service.blob("origin/dev", f"candidates/{snap.genus}/state.json")
        if not raw or sha(raw) != snap.digest:
            raise ValueError("The candidate has changed. A stale analysis cannot replace it.")

    with git_credentials(token):
        verify()
        return service.commit_pages(
            GitHub("Laubscher/Anelloviruses", token), lambda pages: plan(pages, snap, row),
            "Publish independent IQ-TREE analysis for " + snap.genus, before_push=verify,
        )


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=("run", "publish"))
    p.add_argument("--genus", required=True)
    p.add_argument("--scope", required=True, choices=SCOPES)
    p.add_argument("--molecule", required=True, choices=tuple(MODELS))
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--minutes", type=int, default=320)
    p.add_argument("--repo", type=Path, default=Path.cwd())
    p.add_argument("--work", type=Path, default=Path("work/iqtree"))
    args = p.parse_args(argv)
    snap = Snapshot.read(args.repo, args.genus)
    folder = args.work.absolute() / snap.digest
    name = f"{args.scope}-{args.molecule}"
    result = folder / (name + ".json")
    if args.action == "publish":
        row = json.loads(result.read_bytes())
        if keyname(row) != name:
            raise ValueError("Unexpected analysis artifact")
        publish(args.repo, snap, row)
        return
    if args.minutes < 1 or args.threads < 1:
        p.error("Provide positive minutes and threads")
    row = run(snap, args.scope, args.molecule, args.work, args.minutes * 60, args.threads)
    if row is None:
        print("Time budget reached. Repeat the same analysis to resume from available checkpoints.")
    else:
        others = [json.loads(path.read_bytes()) for path in sorted(folder.glob("*.json"))
                  if path != result and path.stem in {s+"-"+m for s in SCOPES for m in MODELS}]
        html = render(snap, [*others, row])
        atomic_bytes(result, encoded(row))
        atomic_bytes(folder / "index.html", html)
        print("Complete", folder / "index.html")
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a") as out:
            print("complete=" + ("true" if row else "false"), file=out)
            print("snapshot=" + snap.digest, file=out)


if __name__ == "__main__":
    main()
