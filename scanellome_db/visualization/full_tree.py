"""Display full candidate trees and independent group diagnostics from the group check."""
import io

from Bio import Phylo

from ..genus_overlay import species_totals
from .trees import trait_scales, tree_record


def review_coloring(dataset, check):
    """Project the current report onto a view, including previously cached trees."""
    field = "group_review"
    meta = dataset["meta"]
    if "colorings" in meta:
        meta["colorings"] = [row for row in meta["colorings"] if row["key"] != field]
    if "filters" in meta:
        meta["filters"] = [name for name in meta["filters"] if name != field]
    flagged = {}
    paired = "iqtree" in check
    if check.get("status") == "assessed":
        for row in check["flags"]:
            for key in row["accessions"]:
                flagged.setdefault(key, set()).add(row.get("topology"))
    nodes, tips = [], set()
    pending = [dataset["tree"]]
    while pending:
        node = pending.pop()
        node["node_attrs"].pop(field, None)
        nodes.append(node)
        if node.get("children"):
            pending.extend(node["children"])
        else:
            tips.add(node["name"])
    if tips.isdisjoint(flagged):
        return
    if paired:
        values = {key: "NT and AA" if len(kinds) == 2 else "NT only" if "nt" in kinds else "AA only"
                  for key, kinds in flagged.items()}
        colors = [["NT only", "#2565ae"], ["AA only", "#bb581a"], ["NT and AA", "#8e3090"]]
    else:
        values = dict.fromkeys(flagged, "Flagged")
        colors = [["Flagged", "#cc143b"]]
    meta.setdefault("colorings", []).append(dict(
        key=field, title="Group review", type="categorical",
        scale=colors + [["Other tips", "#7d93a5"]],
    ))
    meta.setdefault("filters", []).append(field)
    for node in reversed(nodes):
        if node.get("children"):
            children = {child["node_attrs"].get(field, {}).get("value") for child in node["children"]}
            if None in children or len(children) != 1:
                continue
            label = children.pop()
        else:
            label = values.get(node["name"], "Other tips")
        node["node_attrs"][field] = {"value": label}


def whole_record(check, records, descriptor, version, producer_commit):
    from ..candidate_pages import group_of, sha256
    from ..group_check import _paired

    genus = check["genus"]
    if check["status"] != "assessed" or sha256(check["newick"].encode()) != check["tree_sha256"]:
        raise ValueError("Missing or altered whole-genus tree")
    reps = set(descriptor["representatives"]).intersection(records)
    published = set(descriptor.get("published_representatives", []))
    info = {key: dict(representative=key in reps, group=group_of(genus, tags),
                      species=tags["SPECIES"])
            for key, (_, tags) in records.items()}
    no_hits = set(check.get("no_hit_accessions", []))
    multiple = set(check.get("multiple_species_accessions", []))
    held = no_hits | multiple
    if not held.isdisjoint(records) or not multiple.isdisjoint(no_hits):
        raise ValueError("Duplicate review tip")
    groups = dict(check["groups"])
    review_labels = (("Unassigned", no_hits, "#d60078"), ("Multiple species", multiple, "#e87800"))
    for label, tips, _ in review_labels:
        if tips:
            info.update({k: dict(representative=False, group=label, species=label) for k in tips})
            groups[label] = len(tips)
    pair = {}
    if _paired(check):
        from .dual_trees import _rooted, validate_pair

        if sha256(check["aa_newick"].encode()) != check["aa_tree_sha256"]:
            raise ValueError("Missing or altered whole-genus amino acid tree")
        validate_pair(check["iqtree"], check["newick"], check["aa_newick"], list(info))
        pair = {"iqtree": check["iqtree"], "aa_newick": check["aa_newick"]}
    counts = dict(n=len(info), r=len(reps), groups=groups,
                  sp=len({row["species"] for row in info.values()}))
    if pair:
        fasttree = pair["iqtree"].get("engine") == "FastTree"
        root, species = _rooted(check["newick"], info, counts, genus, fasttree=fasttree)
    else:
        root, species = tree_record(Phylo.read(io.StringIO(check["newick"]), "newick"), info, counts, genus)
    for label, tips, _ in review_labels:
        if tips:
            del species[label]
    scales = trait_scales(species, check["groups"])
    if held:
        for scale in scales:
            if scale["key"] in {"group", "species"}:
                scale["scale"].extend([[label, color] for label, tips, color in review_labels if tips])
    scales.append(dict(key="genotype", title="Genotype", type="categorical"))
    pending = [root]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
            continue
        key, attrs = node["name"], node["node_attrs"]
        if key in held:
            attrs["review_status"] = {"value": "multiple_species" if key in multiple else "no_hit"}
            label = "Multiple species" if key in multiple else "No hit"
            attrs["candidate_status"] = {"value": label + " - pending review"}
            continue
        for field in ("HOST", "ICTV", "GENOTYPE"):
            attrs[field.lower()] = {"value": records[key][1].get(field, "n/a")}
        status = "Other accession"
        if key in reps:
            status = "Published representative" if key in published else "New candidate representative"
        attrs["candidate_status"] = {"value": status}
    meta = dict(title=f"{genus} {version} - Full candidate tree",
                colorings=scales, filters=["group", "species", "representative"],
                panels=["tree"], scanellome={"lifecycle": "candidate"},
                display_defaults=dict(layout="rect", color_by="group",
                                      distance_measure="div", language="en"),
                description="Legacy whole-genus tree used for the cross-group check. Original candidate labels are retained. "
                            "The midpoint root is for display. Download the original Newick under Methods.")
    if pair:
        engine = f"FastTree {pair['iqtree']['version']}" if fasttree else "IQ-TREE 2"
        meta["description"] = (
            f"{engine} - NT ({pair['iqtree']['models']['nt']}). Separate nucleotide and amino acid trees use the same tips. "
            "Cross-group flags identify the topology or topologies producing each alert. "
            "Neither topology changes species or group assignments. Midpoint rooting is for display only."
        )
    preview = dict(input_kind="candidate_sequences", label="Full candidate tree", source_label="group_review.json",
                   candidates=len(records), references=0,
                   whole_tree=True, new_representatives=sorted(reps - published))
    if no_hits:
        preview["no_hit_accessions"] = sorted(no_hits)
        meta["description"] += " Pink diamonds mark ORF1s with no hit."
    if multiple:
        preview["multiple_species_accessions"] = sorted(multiple)
        meta["description"] += " Orange triangles mark ORF1s matching multiple species."
    if held:
        meta["description"] += " Pending tips are included in the full tree and omitted from the group check."
    dataset = {"version": "v2", "meta": meta, "tree": root}
    review_coloring(dataset, check)
    return dict(name=genus, version=version, revision=producer_commit, species=species_totals(species),
                n=len(info), r=len(reps), groups=check["groups"], preview=preview,
                json=dataset, newick=check["newick"], **pair,
                proposed_metadata={k: tags for k, (_, tags) in records.items()},
                provenance={"candidate_tree": {"omitted_records": descriptor.get("omitted_records", [])}})
