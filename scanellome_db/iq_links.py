"""Link only IQ-TREE results belonging to the candidate being published."""

import json
from pathlib import Path

from .config import GENERA, GROUPS


def iq_link(genus):
    return '<a href="iqtree/' + genus.lower() + '/index.html">IQ-TREE</a>'


def _current(pages, genus, entry):
    folder = Path(pages) / "candidates/iqtree" / genus.lower()
    stamp = folder / "snapshot.txt"
    page = folder / "index.html"
    return (entry.get("state_sha256") and folder.resolve() == folder.absolute()
            and not stamp.is_symlink() and stamp.is_file() and not page.is_symlink()
            and page.is_file() and stamp.read_bytes().strip() == entry["state_sha256"].encode())


def attach(pages, files, *, catalog=None, publishing=None):
    if catalog is None:
        catalog = json.loads(files["candidates/catalog.json"])["genera"]
    index = "candidates/index.html"
    for genus, entry in catalog.items():
        if genus not in GENERA.values():
            continue
        slug = genus.lower()
        link = (iq_link(genus) + ' - ').encode()
        legacy = (iq_link(genus) + " " + chr(183) + " ").encode()
        active = genus == publishing or _current(pages, genus, entry)
        if index in files:
            start = ('<a href="' + slug + '.html">').encode()
            html = files[index].replace(legacy, b"").replace(link, b"")
            files[index] = html.replace(start, link + start, 1) if active else html
        group = "candidates/" + slug + ".html"
        if genus in GROUPS and group in files:
            start = b'<section class="notice" id="group-check">'
            html = files[group].replace(legacy, b"").replace(link, b"")
            files[group] = html.replace(start, start + link, 1) if active else html
