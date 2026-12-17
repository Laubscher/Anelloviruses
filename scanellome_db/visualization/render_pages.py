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


def render(folder, mode, allsets, slug="", index=""):
    if mode not in ("local", "catalog", "tree"):
        raise ValueError(f"Unsupported page mode {mode}")
    local, separate = mode == "local", mode == "tree"
    active = {name.lower(): name for name in TREE_GENERA if name.lower() in allsets}
    if set(active) != set(allsets) or any(
        allsets[k]["name"] != n for k, n in active.items()
    ):
        raise ValueError("Invalid genus or mismatched catalog key")
    if separate and slug not in active:
        raise ValueError("Unknown genus page")
    sets = allsets if local else ({slug: allsets[slug]} if separate else {})
    data = {"mode": mode, "initial": slug if separate else "", "sets": sets}
    page = (HERE / "shell.html").read_text(encoding="utf-8")
    page = re.sub(
        r"@@CATALOGSTART@@(.*?)@@CATALOGEND@@",
        lambda m: "" if separate else m[1],
        page,
        flags=re.S,
    )

    def asset(rel, mime):
        if local:
            return uri(Path(folder) / rel, mime)
        return ("../" if separate else "") + rel

    reader = ""
    if local:
        reader = (
            "<script>" + (HERE / "reader.js").read_text(encoding="utf-8") + "</script>"
        )
    elif separate:
        reader = '<script src="reader.js?v=8"></script>'
    options = "".join(
        f'<option value="{key}">{name}</option>' for key, name in active.items()
    )
    title = (active[slug] + " - " if separate else "") + "SCANellome Database"
    values = {
        "LOGO": asset("blue.png", "image/png"),
        "SOURCELINK": (
            '<a href="https://registry.npmjs.org/auspice/-/auspice-3.2.0.tgz">Original Auspice source (.tgz)</a>'
            if local
            else '<a href="viewer-source.zip?v=8" download>Download the adapted viewer source and license (.zip)</a>'
            if separate
            else ""
        ),
        "TITLE": title,
        "BG": asset("bgT.jpg", "image/jpeg"),
        "ADVENT": asset("assets/fonts/AdventPro-Medium.ttf", "font/ttf"),
        "DL": "" if separate else links(index),
        "CARDS": "" if separate else cards(allsets, local, pending=True),
        "ASSETS": "" if local else "'self' ",
        "POLICY": "'self' " if separate else "",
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
