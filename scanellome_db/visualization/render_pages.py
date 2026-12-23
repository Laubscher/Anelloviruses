import base64
from functools import lru_cache
import hashlib
import html
import json
import re
from html.parser import HTMLParser
from pathlib import Path

if __package__:
    from .comparisons import comparisons
else:
    from comparisons import comparisons

HERE = Path(__file__).resolve().parent
LATEST_PRIMATES = "https://api.github.com/repos/Laubscher/Anelloviruses/releases/latest"
SMALL = (
    "Hetorquevirus",
    "Sadetorquevirus",
    "Yodtorquevirus",
    "Lamedtorquevirus",
    "Memtorquevirus",
    "Samektorquevirus",
)
TREE_GENERA = ("Alphatorquevirus", "Betatorquevirus", "Gammatorquevirus", *SMALL)
COLORS = {
    "Anellovirus": "#e6e6e6",
    "Alphatorquevirus": "#79b3d4",
    "Betatorquevirus": "#ff974b",
    "Gammatorquevirus": "#d6a4f1",
    "Hetorquevirus": "#74bc9b",
    "Sadetorquevirus": "#4b8bda",
    "Yodtorquevirus": "#ffffb3",
    "Lamedtorquevirus": "#ff80b3",
    "Memtorquevirus": "#94b8b8",
    "Samektorquevirus": "#ff6666",
}


@lru_cache(maxsize=2)
def asset_url(name):
    # The extracted source archive cannot contain a copy of itself.
    if not __package__ and name == "viewer-source.zip":
        return name
    return name + "?v=" + hashlib.sha256((HERE / name).read_bytes()).hexdigest()[:12]


def encode(obj):
    text = json.dumps(obj, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return text.replace("<", "\\u003c")


def uri(path, mime):
    return (
        "data:"
        + mime
        + ";base64,"
        + base64.b64encode(path.read_bytes()).decode("ascii")
    )


class Releases(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tags = {}

    def handle_starttag(self, name, attrs):
        if name != "a":
            return
        url = dict(attrs).get("href") or ""
        prefix = "https://github.com/Laubscher/Anelloviruses/releases/tag/"
        if not url.startswith(prefix):
            return
        tag = url[len(prefix) :]
        if not re.fullmatch(r"[A-Za-z]+(?:_20[0-9]{2}\.[0-9]+)?", tag):
            raise ValueError("Unsupported tag " + tag)
        genus = tag.split("_")[0]
        if genus in self.tags:
            raise ValueError("Duplicate releases for " + genus)
        self.tags[genus] = tag, url


def links(index):
    releases = Releases()
    releases.feed(index)
    if set(releases.tags) != set(COLORS):
        raise ValueError("Check catalog releases before regenerating the page")
    result = []
    for genus, (tag, url) in releases.tags.items():
        label = "Lamedtorquevirus_2024.2" if tag == "Lamedtorquevirus" else tag
        suffix = " (Primates)" if genus == "Anellovirus" else ""
        result.append(
            f'<a rel="noreferrer" target="_blank" style="background:{COLORS[genus]}" '
            f'href="{url}">{label}{suffix}</a>'
        )
    return "".join(result)


def cards(sets, local, *, pending=False):
    result = []
    for name in TREE_GENERA:
        key = name.lower()
        if key not in sets:
            if pending and name not in SMALL:
                result.append(
                    f'<div class="tile pending" style="--tile:{COLORS[name]}" '
                    f'aria-disabled="true" data-pending-key="{key}">{name}'
                    "<small>Tree not yet published</small></div>"
                )
            continue
        record = sets[key]
        title = f"{int(record['n'])} sequences"
        version = html.escape(str(record["version"]))
        href = "#" + key if local else "phylogeny/" + key + ".html"
        result.append(
            f'<a class="tile" style="--tile:{COLORS[name]}" href="{href}" data-key="{key}">'
            f"{name}<small>Open in Auspice - {title} - {version}</small></a>"
        )
    return "".join(result)


def _unclassified_picker(record, context):
    # Existing single-genus and group pages already carry their verified snapshot.
    snapshot = record.get("provenance", {}).get("candidate_tree", {})
    keys = context.get("curation_overlay", snapshot.get("curation_overlay", []))
    selected = [k for k in keys if k in record.get("proposed_metadata", {})
                and k not in context.get("eligible", {}) and re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]", k)]
    if not selected:
        return ""
    return ('<select id="unclassifiedPicker" aria-label="Curate Unclassified accessions in this tree" '
            'title="Review genus, group and species" hidden>'
            f'<option value="">Unclassified ({len(selected)})</option>'
            + "".join(f'<option value="{key}">{key}</option>' for key in selected) + '</select>')


def candidate_fasta_link(genus, filename, count, *, version=None):
    label = {"all_sequences.fasta": "All retained sequences",
             "representatives.fasta": "Cluster representatives only"}[filename]
    prefix = html.escape(genus.lower(), quote=True) + "/"
    total = f" ({count:,})" if type(count) is int and count >= 0 else ""
    download = "download"
    if (filename == "representatives.fasta" and isinstance(version, str)
            and re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*(?:\.rc[1-9][0-9]*)?", version)
            and re.fullmatch("[A-Za-z]+", genus)):
        download = f'download="{genus.capitalize()}_{version}.fasta"'
    return f'<a {download} href="{prefix}{filename}">FASTA - {label}{total}</a>'


def candidate_fasta_links(genus, *, representatives, sequences=None, include_all=False, version=None):
    """Use genus totals even when the current view is a filtered group."""
    links = []
    if include_all:
        links.append(candidate_fasta_link(genus, "all_sequences.fasta", sequences))
    links.append(candidate_fasta_link(genus, "representatives.fasta", representatives, version=version))
    return " - ".join(links)


def preview_notes(record, *, public=False):
    translation = record.get("translation", {})
    counts = translation.get("counts", {})
    content = ""
    if translation.get("policy") == "protein-x":
        labels = (
            ("x_codons", "X codons"),
            ("ambiguous_codons", "Ambiguous codons"),
            ("internal_stops", "Certain internal stops"),
            ("noncanonical_starts", "Noncanonical starts"),
            ("missing_terminal_stops", "Missing or unresolved terminal stops"),
        )
        content += '<p class="translationCounts">' + " - ".join(
            label + ": " + str(int(counts.get(key, 0))) for key, label in labels
        ) + "</p>"
        content += (
            "<p>X is an alignment placeholder, not validation of an ORF or classification. "
            "Nucleotides behind X placeholders are retained.</p>"
        )
    warnings = record["preview"].get("warnings", [])
    if warnings:
        content += f"<details><summary>Review notes ({len(warnings)})</summary><ul>"
        content += "".join("<li>" + html.escape(
            note.replace("see inputs.json", "see Review and Tree snapshot below") if public else note
        ) + "</li>" for note in warnings)
        content += "</ul></details>"
    omitted = record.get("provenance", {}).get("candidate_tree", {}).get("omitted_records", [])
    if omitted:
        content += (f'<details class="treeOmissions"><summary>{len(omitted)} retained record(s) omitted from trees for this genus</summary>'
                    '<p>These records remain in the candidate and its review queue. They could not be aligned; other sequences are shown.</p><ul>')
        for row in omitted:
            content += '<li>' + html.escape(str(row["accession"])) + ': ' + html.escape(str(row.get("detail") or row["reason"])) + '</li>'
        content += '</ul></details>'
    return content


def render(folder, mode, allsets, slug="", index="", *, public=False, source_href=None, cached_comparison=None, assets=None, cached_aa=None, paired_view=None):
    if mode not in ("local", "catalog", "tree", "preview"):
        raise ValueError(f"Unsupported page mode {mode}")
    preview = mode == "preview"
    local, separate = mode == "local", mode in ("tree", "preview")
    genera = TREE_GENERA
    if preview:
        if __package__:
            from ..config import GENERA
        else:
            from config import GENERA

        genera = tuple(GENERA.values())
    active = {name.lower(): name for name in genera if name.lower() in allsets}
    if set(active) != set(allsets) or any(
        allsets[k]["name"] != n for k, n in active.items()
    ):
        raise ValueError("Invalid genus or mismatched catalog key")
    if separate and slug not in active:
        raise ValueError("Unknown genus page")
    sets = allsets if local else ({slug: allsets[slug]} if separate else {})
    data = {"mode": mode, "initial": slug if separate else "", "sets": sets}
    if public:
        data["public"] = True
    if mode == "catalog":
        data["latestPrimates"] = LATEST_PRIMATES
    group = allsets[slug].get("preview", {}).get("group") if preview else None
    whole = preview and allsets[slug]["preview"].get("whole_tree") is True
    if group is not None and (not isinstance(group, str) or not re.fullmatch(r"[A-Z]+", group)):
        raise ValueError("Invalid candidate tree group")
    if source_href is None:
        source_href = "viewer-source.zip" if public else "../../viewer-source.zip" if group else "../viewer-source.zip"
    if source_href not in {"viewer-source.zip", "../viewer-source.zip", "../../viewer-source.zip"}:
        raise ValueError("Invalid viewer source path")
    annotation = curation = None
    target_iq = False
    if preview and public:
        record = allsets[slug]
        context = record.get("annotation_context")
        publication = record.get("candidate_publication", {})
        if (isinstance(context, dict) and publication.get("status") == "current"
                and context.get("schema") == "scanellome-candidate-annotation-context-v1"
                and context.get("genus") == record["name"]
                and context.get("state_sha256") == publication.get("state_sha256")
                and record["preview"]["input_kind"] == "candidate_sequences"):
            annotation = context
        review_context = record.get("curation_context")
        if (isinstance(review_context, dict) and publication.get("status") == "current"
                and review_context.get("schema") == "scanellome-candidate-curation-context-v1"
                and review_context.get("genus") == record["name"]
                and review_context.get("state_sha256") == publication.get("state_sha256")
                and record["preview"]["input_kind"] == "candidate_sequences"):
            curation = review_context
            target_iq = (
                record.get("iqtree", {}).get("engine") == "FastTree"
                and not record["preview"].get("targeted")
                and publication.get("target_version") == record["version"]
                and type(publication.get("generation")) is int and publication["generation"] >= 0
                and isinstance(publication.get("state_sha256"), str)
                and bool(re.fullmatch(r"[0-9a-f]{64}", publication["state_sha256"]))
            )
    page = (HERE / "shell.html").read_text(encoding="utf-8")
    page = re.sub(r"@@ALIGNEDSTART@@(.*?)@@ALIGNEDEND@@", lambda m: "" if whole else m[1], page, flags=re.S)
    page = re.sub(
        r"@@CATALOGSTART@@(.*?)@@CATALOGEND@@",
        lambda m: "" if separate else m[1],
        page,
        flags=re.S,
    )
    if preview:
        page = re.sub(r"@font-face\{[^}]*\}", "", page)

    def asset(rel, mime):
        if preview:
            return uri(HERE / rel, mime) if rel == "blue.png" else ""
        if local:
            return uri(Path(folder) / rel, mime)
        return ("../" if separate else "") + rel

    reader = ""
    section = "candidates" if preview else "phylogeny"
    online = assets is not None
    if online:
        if not separate or (preview and not public):
            raise ValueError("Only published trees have external assets")
        assets["phylogeny/reader.js"] = (HERE / "reader.js").read_bytes()
        prefix = "../phylogeny/" if preview else ""
        reader = f'<script src="{prefix}{asset_url("reader.js")}"></script>'
    elif local or preview:
        reader = (
            "<script>" + (HERE / "reader.js").read_text(encoding="utf-8") + "</script>"
        )
    elif separate:
        reader = f'<script src="{asset_url("reader.js")}"></script>'
    options = "".join(
        f'<option value="{key}">{name}</option>' for key, name in active.items()
    )
    title = (active[slug] + " - " if separate else "") + "SCANellome Database"
    notice = ""
    if preview:
        review = allsets[slug]["preview"]
        all_sequences = review["input_kind"] == "candidate_sequences"
        title = active[slug] + (" - group " + group if group else "") + " - Provisional tree - SCANellome Database"
        scope = ("All retained sequences" + (" in group " + group if group else "")
                 if all_sequences else "Candidate representatives only")
        held = len(review.get("no_hit_accessions", [])) + len(review.get("multiple_species_accessions", []))
        if review.get("targeted"):
            title = active[slug] + " - Targeted IQ-TREE review - SCANellome Database"
            scope = "Selected tips only, including pending reviews where indicated. This tree does not alter assignments"
        elif held:
            scope = f'{review["candidates"]} retained sequences + {held} awaiting review'
        button = ""
        notice = (
            '<section id="previewNotice" aria-label="Review status"><strong>'
            + html.escape(review["label"])
            + "</strong><span>" + scope + ". This is not a published release.</span>"
            + f"<span>{allsets[slug]['n']} sequences - {allsets[slug]['r']} representatives"
            + " - Source: " + html.escape(review["source_label"]) + "</span>"
            + preview_notes(allsets[slug], public=public) + "</section>"
        )
        if all_sequences:
            star = 'path d="M0 -5.45 L1.53 -2.08 L5.19 -1.68 L2.46 .79 L3.21 4.4 L0 2.59 L-3.21 4.4 L-2.46 .79 L-5.19 -1.68 L-1.53 -2.08 Z"'
            circle = 'circle r="3.5"'

            def symbol(shape, label, rim=""):
                mark = f'<{shape} class="{rim}"/><{shape} class="separator"/>' if rim else f'<{shape}/>'
                return f'<span><svg aria-hidden="true" viewBox="-7 -7 14 14">{mark}</svg>{label}</span>'

            entries = [symbol(star, "Published representative"),
                       symbol(star, "New candidate representative", "newCandidate"),
                       symbol(circle, "Other accession")]
            if "new_accessions" in allsets[slug]["json"]["meta"].get("scanellome", {}):
                entries.append(symbol(circle, "New accession", "newDot"))
            legend = '<div class="candidateLegend" aria-label="Tree symbols">' + "".join(entries) + "</div>"
            notice = notice.replace("</section>", legend + "</section>", 1)
        if public:
            published = allsets[slug]["candidate_publication"]
            generation = published["generation"]
            tree_generation = published["tree_generation"]
            status = (
                f"Current candidate generation {generation}. Tree built from generation {tree_generation}."
                if published["status"] == "current" else
                f"Current candidate generation {generation}. Showing the previous compatible tree from generation {tree_generation}."
            )
            key = active[slug].lower()
            if curation:
                button = '<button id="curationOpen" type="button" hidden>Curate accessions</button>'
                button = _unclassified_picker(record, curation) + button
                if curation.get("start_alerts"):
                    button = ('<select id="startAlertPicker" aria-label="Review unusual ORF1 starts" '
                              'title="Choose a candidate to inspect its ORF1 start" hidden></select>' + button)
            if target_iq:
                button += '<button id="targetIQOpen" type="button">Request IQ-TREE</button>'
            if annotation:
                notice = notice.replace("</section>", '<p>Click a tip to <strong>Edit host</strong> for that accession. Click a representative star to <strong>Edit genotype</strong> for the cluster.</p></section>', 1)
                conflicts = annotation.get("conflicts", {})
                if conflicts:
                    details = '<details><summary>' + str(len(conflicts)) + ' genotype annotation(s) need review</summary><ul>'
                    details += ''.join('<li>' + html.escape(str(key)) + ': ' + html.escape(str(value.get("reason", "Cluster metadata changed"))) + '</li>' for key, value in sorted(conflicts.items()))
                    notice = notice.replace("</section>", details + '</ul></details></section>', 1)
            elif allsets[slug].get("annotation_error"):
                notice = notice.replace("</section>", '<p>Genotype editing unavailable: ' + html.escape(str(allsets[slug]["annotation_error"])) + '</p></section>', 1)
            notice = notice.replace(
                "</section>", '<p><strong>' + status + '</strong></p><p>'
                + f"{published['open_review']} open review records.</p><p>"
                + ("<strong>Whole genus</strong> " if group else "")
                + candidate_fasta_links(key, representatives=published["representatives"],
                                        sequences=published.get("sequences"), include_all=all_sequences,
                                        version=published.get("target_version") or (
                                            record["version"] if published["status"] == "current" else None))
                + '</p><p>'
                + f'<a href="{key}/review.html">Review</a> - '
                + f'<a download href="{key}/review.tsv">Review TSV</a> - '
                + (f'<a href="{key}/tree_snapshot.json">Tree snapshot</a> - ' if all_sequences else '')
                + f'<a href="{key}/state.json">State</a></p></section>', 1,
            )
            if group or whole:
                group_links = []
                for entry in published.get("groups", []):
                    label = entry.get("group", "")
                    href = entry.get("href", "")
                    if not re.fullmatch(r"[A-Z]+", label) or href != key + "-" + label.lower() + ".html":
                        raise ValueError("Invalid candidate group navigation")
                    selected = ' aria-current="page"' if label == group else ''
                    text = "Group " + label + (" (unavailable)" if entry.get("status") == "unavailable" else "")
                    group_links.append('<a href="' + href + '"' + selected + '>' + text + '</a>')
                group_nav = ('<nav aria-label="Candidate groups"><a href="' + key + '.html">All groups</a>'
                             + "".join(group_links) + '</nav>')
                notice = notice.replace("</section>", group_nav + "</section>", 1)
        label = "Candidate " + str(allsets[slug]["version"]) + (" - Group " + group if group else "")
        if review.get("targeted"):
            label = "Targeted IQ-TREE review - " + str(allsets[slug]["version"])
        if whole:
            label += " - Full tree"
        if public and published["status"] != "current":
            label += " - Previous tree"
        notice = notice.replace(
            'aria-label="Review status">',
            'aria-label="Review status"><details id="candidateDetails"><summary>'
            + html.escape(label) + '<span>Details</span></summary><div class="candidateInfo">',
            1,
        ).replace("</section>", "</div></details>" + button + "</section>", 1)
    navigation = ""
    if public:
        navigation = '<a href="../index.html">Published databases</a><a id="candidatesNav" aria-current="page" href="index.html">Candidates</a>'
        if whole:
            navigation += '<a href="' + slug + '.html">All groups</a>'
        elif group and published.get("whole_tree"):
            navigation += '<a href="' + slug + '-whole.html">Full tree</a>'
    elif not local and not preview and (Path(folder) / "candidates/index.html").is_file():
        target = ("../" if separate else "") + "candidates/index.html"
        navigation = '<a id="candidatesNav" href="' + target + '">Candidates</a>'
    protein = None
    if separate and "iqtree" in sets[slug]:
        if __package__:
            from .dual_trees import companion
            protein = companion(sets[slug])
        else:
            # The standalone archive redraws the original AA display tree without
            # the inference dependencies. Always regenerate comparisons from it.
            if not paired_view or paired_view["newick"] != sets[slug]["aa_newick"]:
                raise ValueError("Missing or inconsistent archived AA tree")
            protein = {key: paired_view[key] for key in ("newick", "description", "tree")}
    tables = {}
    if not whole:
        for key, record in sets.items():
            table = cached_comparison if separate and cached_comparison else comparisons(record)
            if online:
                from .tree_assets import prepare_assets
                stem = key + ("-" + group.lower() if group else "")
                brief, table = prepare_assets(assets, section, stem, record, table)
                data["sets"] = {key: brief}
            tables[key] = table
            if protein is not None:
                protein_table = cached_aa or comparisons({"json": {"tree": protein["tree"]}, "fasta": record["fasta"]})
                if online:
                    _, protein_table = prepare_assets(assets, section, stem, record, protein_table, prefix="changes-aa-")
                protein["comparison"] = protein_table
    fast_pair = protein is not None and sets[slug]["iqtree"].get("engine") == "FastTree"
    has_orfs = preview and sets[slug].get("cluster_orf1")
    values = {
        "CLUSTERDIALOG": (HERE / "cluster.html").read_text(encoding="utf-8") if has_orfs else "",
        "CLUSTERCLIENT": (HERE / "cluster.js").read_text(encoding="utf-8") if has_orfs else "",
        "TREEENGINE": "FastTree" if fast_pair or protein is None else "IQ-TREE",
        "IQPAIR": ('<script type="application/json" id="iq-aa">' + encode(protein) + '</script>'
                   if protein is not None else ""),
        "NEWICKORIGIN": (
            "The Newick preserves the selected FastTree topology before midpoint rooting, with SH-like local support where available."
            if fast_pair else
            "The Newick preserves the selected IQ-TREE topology before midpoint rooting, with SH-aLRT/UFBoot support where available."
            if protein is not None else
            "The Newick preserves the original FastTree topology before midpoint rooting, with SH-like local support values."
        ),
        "CONNECT": (" " + LATEST_PRIMATES if mode == "catalog" else
                    " https://api.github.com" if preview and public else "") + (" 'self'" if online else ""),
        "DATALOADING": ("Mutation details and alignments load on demand." if online and not whole else
                        "External links require a connection."),
        "GITHUBAUTH": (
            '<div id="githubAuth" aria-label="GitHub account">'
            '<span id="githubAccount">Not connected</span> '
            '<button id="githubSignIn" type="button">Connect GitHub</button> '
            '<button id="githubSignOut" type="button" hidden>Disconnect</button>'
            '<span id="githubStatus" role="status" aria-live="polite"></span></div>'
        ) if preview and public else "",
        "GITHUBAUTHCLIENT": (HERE / "github_auth.js").read_text(encoding="utf-8") if preview and public else "",
        "CURATIONDIALOG": (HERE / "curation.html").read_text(encoding="utf-8") if curation else "",
        "TARGETIQCLIENT": (HERE / "target_iq.js").read_text(encoding="utf-8") if target_iq else "",
        "CURATIONCLIENT": (HERE / "curation_client.js").read_text(encoding="utf-8") if curation else "",
        "ANNOTATIONCLIENT": (HERE / "annotation_client.js").read_text(encoding="utf-8") if annotation or curation else "",
        "ANNOTATIONDIALOG": (
            '<dialog id="annotationDialog" aria-labelledby="annotationTitle">'
            '<div class="top"><h2 id="annotationTitle">Annotate genotype</h2><button id="annotationClose" type="button" aria-label="Close">×</button></div>'
            '<div class="content"><p><span id="annotationSubject">Representative</span> - <strong id="annotationRepresentative"></strong></p><p id="annotationScope"></p>'
            '<p id="annotationCurrent"></p><p id="annotationConflict" role="status" hidden></p><details id="annotationDetails"><summary>Cluster members</summary><ul id="annotationMembers" class="members"></ul></details>'
            '<label id="annotationLabel" for="annotationValue">Genotype</label><input id="annotationValue" maxlength="64" autocomplete="off" spellcheck="false">'
            '<p class="hint" id="annotationHint">Use letters, digits, dots, underscores or hyphens. Leave empty for n/a.</p>'
            '<div class="actions"><button id="annotationAdd" type="button">Add to changes</button></div><ul id="annotationPending"></ul>'
            '<p id="annotationAccount" class="hint">Use Connect GitHub in the page header to save changes.</p>'
            '<p id="annotationStatus" role="status" aria-live="polite">Add changes, connect GitHub, then save the batch.</p>'
            '<div class="actions"><button id="annotationSave" type="button" disabled>Save to GitHub</button>'
            '<a id="annotationCommit" href="#" target="_blank" rel="noreferrer" hidden>View saved request on GitHub</a></div>'
            '<p class="hint">Saving creates a request on dev. Candidate processing applies validated changes and refreshes the tree. Published releases are separate.</p></div></dialog>'
        ) if annotation else "",
        "LOGO": asset("blue.png", "image/png"),
        "SOURCELINK": (
            '<a href="' + source_href + '" download>Download the adapted viewer source and license (.zip)</a>'
            if preview
            else '<a href="https://registry.npmjs.org/auspice/-/auspice-3.2.0.tgz">Original Auspice source (.tgz)</a>'
            if local
            else f'<a href="{asset_url("viewer-source.zip")}" download>Download the adapted viewer source and license (.zip)</a>'
            if separate
            else ""
        ),
        "TITLE": title,
        "PREVIEW": notice,
        "CANDIDATENAV": navigation,
        "HOMEHIDDEN": " hidden" if preview else "",
        "ALIGNHIDDEN": " hidden" if whole else "",
        "FULLTREE": "Full tree" if whole else "Full group" if group else "Full input set" if preview else "Full genus",
        "FILTERHINT": (
            "Full tree clears all filters."
            if whole else
            "Select a species within this group. Full group clears filters. The tree, root and mutation coordinates stay unchanged."
            if group else
            "Select a group, then an optional species. Full input set clears filters. "
            "The tree, root and mutation coordinates stay unchanged."
            if preview else
            "Select a group, then an optional species. Full genus clears filters. "
            "The tree, root and mutation coordinates stay unchanged."
        ),
        "SEQUENCEREFERENCE": "the supplied candidate FASTA" if preview else "SCANellome",
        "BG": asset("bgT.jpg", "image/jpeg"),
        "ADVENT": asset("assets/fonts/AdventPro-Medium.ttf", "font/ttf"),
        "DL": "" if separate else links(index),
        "CARDS": "" if separate else cards(allsets, local, pending=True),
        "ASSETS": "" if local or preview else "'self' ",
        "POLICY": "'self' " if online or (separate and not preview) else "",
        "OPTIONS": options,
        "READER": reader,
        "OFL": (Path(folder) / "assets/fonts/Advent_Pro/OFL.txt").read_text(
            encoding="utf-8"
        )
        if local
        else "",
        "CLIENT": (HERE / "client.js").read_text(encoding="utf-8"),
        "PAYLOAD": encode(data),
        "COMPARISONS": encode(tables),
    }
    return re.sub(r"@@([A-Z]+)@@", lambda m: values[m[1]], page)


def render_preview(record, *, public=False, source_href=None, cached_comparison=None, assets=None, cached_aa=None, paired_view=None):
    """Return a standalone candidate tree without reading or writing Pages assets."""
    review = record.get("preview")
    if not isinstance(review, dict) or review.get("input_kind") not in {"candidate_representatives", "candidate_sequences"}:
        raise ValueError("Expected candidate tree preview metadata")
    if any(not isinstance(review.get(key), str) or not review[key] for key in ("label", "source_label")):
        raise ValueError("Expected a preview label and source label")
    counts = [review.get("candidates"), review.get("references")]
    if review.get("whole_tree"):
        counts.append(len(review.get("no_hit_accessions", [])))
        counts.append(len(review.get("multiple_species_accessions", [])))
    if any(type(count) is not int or count < 0 for count in counts) or sum(counts) != record["n"]:
        raise ValueError("Preview input counts do not match the tree")
    if type(record.get("r")) is not int or not 0 <= record["r"] <= record["n"]:
        raise ValueError("Preview representative count does not match the tree")
    key = record["name"].lower()
    return render(None, "preview", {key: record}, key, public=public, source_href=source_href,
                  cached_comparison=cached_comparison, assets=assets, cached_aa=cached_aa, paired_view=paired_view)
