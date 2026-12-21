"""Keep workflow labels and SCANellome pages free of dotted separators."""

from html import unescape
from pathlib import Path

from scanellome_db import iq_links


ROOT = Path(__file__).resolve().parents[1]
DOTS = {chr(183), chr(0x2022)}


def test_workflows_and_first_party_display_sources_use_plain_separators():
    paths = list((ROOT / ".github/workflows").glob("*.y*ml"))
    for folder in (ROOT / "scanellome_db", ROOT / "scanellome_db/visualization"):
        # reader.js embeds the third-party Auspice bundle.
        paths.extend(p for p in folder.iterdir()
                     if p.suffix in {".py", ".html", ".js"} and p.name != "reader.js")
    assert not [str(p.relative_to(ROOT)) for p in paths
                if DOTS.intersection(unescape(p.read_text(encoding="utf-8")))]


def test_legacy_iq_links_are_updated_once_or_removed_if_stale(tmp_path):
    genus = "Betatorquevirus"
    link = iq_links.iq_link(genus)
    old = f"{link} {chr(183)} "
    pages = {
        "candidates/index.html": '<a href="betatorquevirus.html">Current trees</a>',
        "candidates/betatorquevirus.html": '<section class="notice" id="group-check">Details</section>',
    }
    files = {
        key: (old + page if key.endswith("/index.html") else page.replace("Details", old + "Details")).encode()
        for key, page in pages.items()
    }
    catalog = {genus: {"state_sha256": "a" * 64}}
    for _ in range(2):
        iq_links.attach(tmp_path, files, catalog=catalog, publishing=genus)
        for content in files.values():
            assert content.count(link.encode()) == 1
            assert not DOTS.intersection(content.decode())
    iq_links.attach(tmp_path, files, catalog=catalog)
    assert files == {key: page.encode() for key, page in pages.items()}
