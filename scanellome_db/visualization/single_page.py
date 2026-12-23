"""Publish either public IQ-TREE result, then assemble the verified pair in place."""

import base64
import datetime
import gzip
import io
import json
from pathlib import Path
import re
import shutil
import tempfile

from . import dual_inference as iq, publish
from .collect import read_genus
from .dual_trees import _ALIGNMENT_KEYS, _rooted, _verify_alignment
from .trees import trait_scales
from ..public_jobs import unit_for


def validate_single(record, tips):
    """Verify the original result and its links to the public alignment, even on refresh."""
    single = record["single_iq"]
    alignment, result, unit = single["alignment"], single["result"], single["unit"]
    stage = result["molecule"]
    raw = record["newick"].encode("ascii")
    if (stage not in iq.ALIGNMENTS or "iqtree" in record or "aa_newick" in record
            or unit["translation"] != "public" or alignment["translation"] != "public"
            or unit["source_sha"] != record["revision"] or alignment["input_sha256"] != unit["digest"]
            or not re.fullmatch(rb"[a-zA-Z0-9_:.(),/+\s-]+;", raw) or len(raw) > 12_000_000
            or result != iq._result(alignment, stage, 4, result["iqtree"], raw)):
        raise ValueError("Inconsistent single public IQ-TREE result")
    iq.engine._check_tree(io.StringIO(record["newick"]), tips.keys())
    for key, label in _ALIGNMENT_KEYS.items():
        _verify_alignment(record["fasta"][label], alignment["alignment_sha256"][key], set(tips))


def _record(folder, item, metadata, stats, single, newick):
    alignment, result = single["alignment"], single["result"]
    stage = result["molecule"]
    genus, release = item["genus"], item["version"]
    root, species = _rooted(newick, metadata, stats, genus)
    groups = stats.get("groups", {})
    strategy = re.search(r"Strategy:\s*(\S+)", (folder / "align.log").read_text(errors="replace"))
    settings = dict(version=result["version"], model=iq.MODELS[stage], seed=iq.SEED, ufboot=1000,
                    sh_alrt=1000, tree_sha256=result["tree_sha256"])
    meta = dict(title=f"{genus} - {release} - IQ-TREE {stage.upper()}",
                updated=datetime.datetime.now(datetime.timezone.utc).date().isoformat(),
                colorings=trait_scales(species, groups),
                filters=(["group"] if groups else []) + ["species", "representative"],
                panels=["tree"], scanellome=dict(lifecycle="public", molecule=stage, iqtree=settings),
                display_defaults=dict(layout="rect", color_by="group" if groups else "species",
                                      distance_measure="div", language="en"),
                description=f"IQ-TREE {result['version']} — {stage.upper()} ({iq.MODELS[stage]}). "
                            "Midpoint-rooted for display. Supports use 1,000 SH-aLRT and 1,000 UFBoot replicates.")
    fasta = {_ALIGNMENT_KEYS[k]: base64.b64encode(gzip.compress((folder / path).read_bytes(), mtime=0)).decode()
             for k, path in iq.ALIGNMENTS.items()}
    return dict(name=genus, version=release, repVersion=item["rep_version"], revision=item["revision"],
                n=stats["n"], r=stats["r"], unique=stats["unique"], review=stats["review"],
                species=dict(species), groups=groups, method=strategy[1] if strategy else "--auto",
                aligner=alignment["mafft"], single_iq=single, newick=newick, fasta=fasta,
                json={"version": "v2", "meta": meta, "tree": root})


def single_view(document, record):
    """Use the existing mono-topology viewer, including its single set of mutation chunks."""
    kind = record["single_iq"]["result"]["molecule"]
    stage, pending = ("NT", "AA") if kind == "nt" else ("AA", "NT")
    # Keep the original viewer archive and historical pair publishers compatible.
    # Only the single-page wrapper changes. Fail closed on a template mismatch.
    engine = "FastTree" if 'id="moleculeNavigation" aria-label="FastTree topology"' in document else "IQ-TREE"
    fragments = (
        (f'<section id="moleculeNavigation" aria-label="{engine} topology" hidden>\n<strong>{engine}</strong>',
         '<section id="moleculeNavigation" aria-label="IQ-TREE topology">\n<strong>IQ-TREE</strong>'),
        ('id="tree' + stage + '"', 'disabled id="tree' + stage + '"'),
        ('aria-pressed="false">' + stage + '<span>', 'aria-pressed="true">' + stage + '<span>'),
        ('id="tree' + pending + '"', 'disabled id="tree' + pending + '"'),
        ('<a id="otherTree" target="_blank" rel="noopener noreferrer"></a>',
         '<span role="status">' + pending + ' tree pending</span>'),
        ('The Newick preserves the original FastTree topology before midpoint rooting, with SH-like local support values.',
         'The Newick preserves the original IQ-TREE topology and SH-aLRT/UFBoot support before midpoint rooting.'),
        ('if(!protein)return record;', "if(!protein)return {...record,molecule:record.single_iq.result.molecule};"),
        ("const iq=v.iqtree,unit=", "if(v.single_iq)return '<p>'+escapeHTML(v.json.meta.description)+'</p>';\n const iq=v.iqtree,unit="),
        ("return view?.molecule==='aa'?protein.comparison:changes[current];", "return changes[current];"),
        ("(view.molecule==='aa'?'changes-aa-':'changes-')+part", "'changes-'+part"),
        ("if(protein){\n  if(JSON.parse(doc.getElementById('scan-navigation')",
         "if(view.single_iq){\n  if(JSON.parse(doc.getElementById('scan-navigation')"),
    )
    for old, new in fragments:
        if document.count(old) != 1:
            raise ValueError("Unexpected public tree template: " + old)
        document = document.replace(old, new, 1)
    return document


def _existing(checkout, item):
    key = item["genus"].lower()
    path = checkout / "phylogeny" / (key + ".html")
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError("Unexpected public tree link")
    if not path.exists():
        return None
    record = publish.payload(path.read_text())[key]
    if record["version"] != item["version"]:
        return None
    if "single_iq" not in record and "iqtree" not in record:
        return None
    publish.restore_alignments(path, record)
    publish.validate(record, item["genus"])
    return record


def _marker(key):
    return f"phylogeny/data/{key}/iq-rebuild.json"


def _rebuild(checkout, key, batch, candidate):
    """Keep a complete pair visible during an explicit rebuild of the same release."""
    name = _marker(key)
    path = checkout / name
    if path.resolve() != path.absolute():
        raise ValueError("Unexpected rebuild file link")
    previous = json.loads(iq._checked(path).read_bytes()) if path.exists() else {}
    if previous.get("batch", 0) > batch:
        return None, {}
    if previous.get("batch") == batch:
        if previous.get("done"):
            return None, {}
        if previous["single_iq"]["batch"] != batch:
            raise ValueError("Inconsistent rebuild alignment")
        return previous, {}
    # Only the tree and its proof are needed. The second job supplies the alignment.
    pending = {k: candidate[k] for k in ("newick", "single_iq")}
    return None, {name: iq._encode(dict(batch=batch, **pending))}


def publish_single(folder, item, source, service, api, molecule, *, batch=None):
    """Accept the alignment and one stage, never a checkpoint or an inferred substitute."""
    folder, records = iq._source(folder, 4)
    if molecule not in iq.ALIGNMENTS or (folder / molecule).is_symlink():
        raise ValueError("Unexpected public IQ-TREE stage")
    data, metadata, stats = read_genus(source, item["genus"], item["rep_version"])
    unit = unit_for(item, data)
    if (json.loads(iq._checked(folder / "unit.json").read_bytes()) != unit
            or (folder / "input.fa").read_bytes() != data):
        raise ValueError("Public IQ-TREE release or input changed")
    alignment = iq._read_alignment(folder)
    if alignment["translation"] != "public":
        raise ValueError("Not a public alignment")
    iq._check_projection(folder, records, "public")
    result = json.loads(iq._checked(folder / molecule / "result.json").read_bytes())
    newick = iq._checked(folder / molecule / "tree.nwk").read_text(encoding="ascii").strip()
    if (result.get("molecule") != molecule or len(newick) > 12_000_000
            or not re.fullmatch(r"[a-zA-Z0-9_:.(),/+\s-]+;", newick, re.ASCII)
            or result != iq._result(alignment, molecule, 4, result["iqtree"], newick.encode("ascii"))):
        raise ValueError("Incorrect IQ-TREE molecule or result")
    iq.engine._check_tree(io.StringIO(newick), records.keys())
    single = dict(unit=unit, alignment=alignment, result=result)
    if batch is not None:
        if type(batch) is not int or batch < 1:
            raise ValueError("Expected an immutable public alignment ID")
        single["batch"] = batch
    candidate = _record(folder, item, metadata, stats, single, newick)

    def planner(checkout):
        index = (checkout / "index.html").read_text(encoding="utf-8")
        current = publish.release_tags(index).get(item["genus"])
        if not current or current[0] != item["tag"]:
            raise ValueError("The published release changed. Retaining the current tree.")
        old = _existing(checkout, item)
        changes = {}
        if old and "iqtree" in old:
            if batch is None:
                return {}
            old, changes = _rebuild(checkout, item["genus"].lower(), batch, candidate)
            if old is None:
                return changes
        if old and batch and old["single_iq"].get("batch") != batch:
            if old["single_iq"].get("batch", 0) > batch:
                return {}
            old = None
        with tempfile.TemporaryDirectory(prefix="scanellome-pair-") as root:
            if old is None:
                request = dict(item, prepared_single=candidate)
            else:
                previous = old["single_iq"]
                if previous["unit"] != unit or previous["alignment"] != alignment:
                    raise ValueError("Cannot combine results from different releases or alignments")
                companion = previous["result"]["molecule"]
                if companion not in iq.ALIGNMENTS:
                    raise ValueError("Unexpected pending molecule")
                if companion == molecule:
                    if previous != single:
                        raise ValueError("A different result is already published for this molecule")
                    return {}
                pair = Path(root)
                for name in ("input.fa", "align.log", "alignment.json", *iq.ALIGNMENTS.values()):
                    shutil.copyfile(iq._checked(folder / name), pair / name)
                for record in (candidate, old):
                    stage = record["single_iq"]["result"]
                    target = pair / stage["molecule"]
                    target.mkdir()
                    (target / "tree.nwk").write_text(record["newick"], encoding="ascii")
                    (target / "result.json").write_bytes(iq._encode(stage))
                iq.pair_job(pair, 4)
                request = dict(item, prepared_pair=pair)
                if batch:
                    changes[_marker(item["genus"].lower())] = iq._encode(dict(batch=batch, done=True))
            metadata_repo = service.repo if item["rep_version"] != item["version"] else source
            options = {"sample_repo": service.repo} if hasattr(publish, "sample_history") else {}
            updated, files, errors = publish.plan(checkout, index, [request], item["revision"], False,
                                                  source, web=True, metadata_repo=metadata_repo, **options)
            if errors:
                raise ValueError(" | ".join(errors))
            if "phylogeny/" + item["genus"].lower() + ".html" not in files:
                raise ValueError("No verified public IQ-TREE page was produced")
            return {**files, **changes, "index.html": updated.encode("utf-8")}

    return service.commit_pages(api, planner, "~ publish IQ-TREE " + molecule.upper() + " for " + item["tag"])
