import base64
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
        suffix = " (Primates)" if genus == "Anellovirus" else ""
        result.append(
            f'<a rel="noreferrer" target="_blank" style="background:{COLORS[genus]}" '
            f'href="{url}">{tag}{suffix}</a>'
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


def preview_notes(record):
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
        content += "".join("<li>" + html.escape(note) + "</li>" for note in warnings)
        content += "</ul></details>"
    return content


def render(folder, mode, allsets, slug="", index="", *, public=False):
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
    page = (HERE / "shell.html").read_text(encoding="utf-8")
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
            logo = (
                '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 34 34">'
                '<rect width="34" height="34" rx="8" fill="#165775"/>'
                '<path d="M10 8v18m0-14h8m-8 10h8m0-16v12m0-9h7m-7 6h7" '
                'fill="none" stroke="white" stroke-width="2"/></svg>'
            )
            return "data:image/svg+xml;base64," + base64.b64encode(logo.encode()).decode()
        if local:
            return uri(Path(folder) / rel, mime)
        return ("../" if separate else "") + rel

    reader = ""
    if local or preview:
        reader = (
            "<script>" + (HERE / "reader.js").read_text(encoding="utf-8") + "</script>"
        )
    elif separate:
        reader = '<script src="reader.js?v=8"></script>'
    options = "".join(
        f'<option value="{key}">{name}</option>' for key, name in active.items()
    )
    title = (active[slug] + " - " if separate else "") + "SCANellome Database"
    notice = ""
    if preview:
        review = allsets[slug]["preview"]
        title = active[slug] + " - Provisional tree - SCANellome Database"
        notice = (
            '<section id="previewNotice" aria-label="Review status"><strong>'
            + html.escape(review["label"])
            + "</strong><span>Candidate representatives only. This is not a published release.</span>"
            + f"<span>{review['candidates']} candidates - {review['references']} reference sequences"
            + " - Source: " + html.escape(review["source_label"]) + "</span>"
            + preview_notes(allsets[slug]) + "</section>"
        )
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
            notice = notice.replace(
                "</section>", '<p><strong>' + status + '</strong></p><p>'
                + f"Current candidate: {published['representatives']} representatives; {published['open_review']} open review records. "
                + f'<a download href="{key}/representatives.fasta">Candidate FASTA</a> - '
                + f'<a href="{key}/review.html">Review</a> - '
                + f'<a download href="{key}/review.tsv">Review TSV</a> - '
                + f'<a href="{key}/state.json">State</a></p></section>', 1,
            )
    navigation = ""
    if public:
        navigation = '<a href="../index.html">Published databases</a><a id="candidatesNav" aria-current="page" href="index.html">Candidates</a>'
    elif not local and not preview and (Path(folder) / "candidates/index.html").is_file():
        target = ("../" if separate else "") + "candidates/index.html"
        navigation = '<a id="candidatesNav" href="' + target + '">Candidates</a>'
    values = {
        "LOGO": asset("blue.png", "image/png"),
        "SOURCELINK": (
            '<a href="' + ("viewer-source.zip" if public else "../viewer-source.zip") + '" download>Download the adapted viewer source and license (.zip)</a>'
            if preview
            else '<a href="https://registry.npmjs.org/auspice/-/auspice-3.2.0.tgz">Original Auspice source (.tgz)</a>'
            if local
            else '<a href="viewer-source.zip?v=8" download>Download the adapted viewer source and license (.zip)</a>'
            if separate
            else ""
        ),
        "TITLE": title,
        "PREVIEW": notice,
        "CANDIDATENAV": navigation,
        "HOMEHIDDEN": " hidden" if preview else "",
        "FULLTREE": "Full input set" if preview else "Full genus",
        "FILTERHINT": (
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
        "POLICY": "'self' " if separate and not preview else "",
        "OPTIONS": options,
        "READER": reader,
        "OFL": (Path(folder) / "assets/fonts/Advent_Pro/OFL.txt").read_text(
            encoding="utf-8"
        )
        if local
        else "",
        "CLIENT": (HERE / "client.js").read_text(encoding="utf-8"),
        "PAYLOAD": encode(data),
        "COMPARISONS": encode(
            {key: comparisons(record) for key, record in sets.items()}
        ),
    }
    return re.sub(r"@@([A-Z]+)@@", lambda m: values[m[1]], page)


def render_preview(record, *, public=False):
    """Return a standalone candidate tree without reading or writing Pages assets."""
    review = record.get("preview")
    if not isinstance(review, dict) or review.get("input_kind") != "candidate_representatives":
        raise ValueError("Expected candidate representative preview metadata")
    if any(not isinstance(review.get(key), str) or not review[key] for key in ("label", "source_label")):
        raise ValueError("Expected a preview label and source label")
    counts = [review.get("candidates"), review.get("references")]
    if any(type(count) is not int or count < 0 for count in counts) or sum(counts) != record["n"]:
        raise ValueError("Preview input counts do not match the tree")
    key = record["name"].lower()
    return render(None, "preview", {key: record}, key, public=public)
