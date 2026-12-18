"""Display the exact Newick saved by the candidate group check."""
import io

from Bio import Phylo

from .trees import trait_scales, tree_record


def review_coloring(dataset, check):
    """Project the current report onto a view, including previously cached trees."""
    field = "group_review"
    meta = dataset["meta"]
    if "colorings" in meta:
        meta["colorings"] = [row for row in meta["colorings"] if row["key"] != field]
    if "filters" in meta:
        meta["filters"] = [name for name in meta["filters"] if name != field]
    flagged = set()
    if check.get("status") == "assessed":
        flagged = {key for row in check["flags"] for key in row["accessions"]}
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
    if flagged.isdisjoint(tips):
        return
    meta.setdefault("colorings", []).append(dict(
        key=field, title="Group review", type="categorical",
        scale=[["Flagged", "#cc143b"], ["Other tips", "#7d93a5"]],
    ))
    meta.setdefault("filters", []).append(field)
    for node in reversed(nodes):
        if node.get("children"):
            values = {child["node_attrs"].get(field, {}).get("value") for child in node["children"]}
            if None in values or len(values) != 1:
                continue
            label = values.pop()
        else:
            label = "Flagged" if node["name"] in flagged else "Other tips"
        node["node_attrs"][field] = {"value": label}


def whole_record(check, records, descriptor, version, producer_commit):
    from ..candidate_pages import group_of, sha256

    genus = check["genus"]
    if check["status"] != "assessed" or sha256(check["newick"].encode()) != check["tree_sha256"]:
        raise ValueError("Missing or altered whole-genus tree")
    reps = set(descriptor["representatives"]).intersection(records)
    published = set(descriptor.get("published_representatives", []))
    info = {key: dict(representative=key in reps, group=group_of(genus, tags),
                      species=tags["SPECIES"])
            for key, (_, tags) in records.items()}
    counts = dict(n=len(records), r=len(reps), groups=check["groups"],
                  sp=len({row["species"] for row in info.values()}))
    root, species = tree_record(Phylo.read(io.StringIO(check["newick"]), "newick"), info, counts, genus)
    scales = trait_scales(species, check["groups"])
    scales.append(dict(key="genotype", title="Genotype", type="categorical"))
    pending = [root]
    while pending:
        node = pending.pop()
        if node.get("children"):
            pending.extend(node["children"])
            continue
        key, attrs = node["name"], node["node_attrs"]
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
                description="Whole-genus tree used for the cross-group check. Original candidate labels are retained. "
                            "The midpoint root is for display. Download the original Newick under Methods.")
    preview = dict(input_kind="candidate_sequences", label="Full candidate tree", source_label="group_review.json",
                   candidates=len(records), references=0,
                   whole_tree=True, new_representatives=sorted(reps - published))
    dataset = {"version": "v2", "meta": meta, "tree": root}
    review_coloring(dataset, check)
    return dict(name=genus, version=version, revision=producer_commit, species=dict(species),
                n=len(records), r=len(reps), groups=check["groups"], preview=preview,
                json=dataset, newick=check["newick"],
                proposed_metadata={k: tags for k, (_, tags) in records.items()},
                provenance={"candidate_tree": {"omitted_records": descriptor.get("omitted_records", [])}})
