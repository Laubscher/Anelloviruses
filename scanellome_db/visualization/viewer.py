#!/usr/bin/env python3
# SPDX-License-Identifier: AGPL-3.0-only
import argparse
import base64
import html
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "auspice"
MIME = {".woff": "font/woff", ".woff2": "font/woff2", ".svg": "image/svg+xml", ".png": "image/png"}
POLICY = (
    "default-src 'none'; script-src 'unsafe-inline' blob: data:; "
    "style-src 'unsafe-inline'; font-src data: blob:; img-src data: blob:; "
    "connect-src data: blob:; worker-src blob:; frame-src blob: data:; "
    "object-src 'none'; base-uri 'none'; form-action 'none'"
)
ADAPTER = """
(function () {
  const value = document.getElementById("auspice-dataset").textContent;
  window.SCAN_DATA = JSON.parse(value);
  const name = window.SCAN_NAME;
  window.__scanLocation = new URL("file:///" + name);
  window.__scanLocation.search = location.search;
  function navigate(state, title, url) {
    if (url) window.__scanLocation = new URL(url, window.__scanLocation.href);
    window.__scanHistory.state = state;
  }
  window.__scanHistory = {pushState: navigate, replaceState: navigate, state: {}};
  const nativeFetch = window.fetch.bind(window);
  window.fetch = async function(resource, init) {
    const url = new URL(typeof resource === 'string' ? resource : resource.url || resource.href, 'file:///');
    if (url.protocol === 'blob:' || url.protocol === 'data:') return nativeFetch(resource, init);
    let status = 200, text = '';
    if (url.pathname === '/charon/getAvailable') {
      text = JSON.stringify({datasets: [{request:name, secondTreeOptions:[]}], narratives:[]});
    } else if (url.pathname === '/charon/getDataset' && !url.searchParams.has('type')) {
      text = JSON.stringify(window.SCAN_DATA);
    } else {
      status = 404;
    }
    const reply = new Response(text, {status, headers:{'Content-Type':'application/json'}});
    Object.defineProperty(reply, 'url', {value:url.href});
    return reply;
  };
})();
"""


def uri(asset):
    return (
        "data:" + MIME[asset.suffix] + ";base64," + base64.b64encode(asset.read_bytes()).decode("ascii")
    )


def json_text(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False).replace(
        "<", "\\u003c"
    )


def script(source):
    if re.search(r"</script", source, re.I):
        raise ValueError("Unexpected closing script tag in JS bundle")
    return "<script>\n" + source + "\n</script>\n"


def bundle(tree, name, dest, hook=None, package=ROOT):
    folder = package / "dist"
    data = json.loads(Path(tree).read_text(encoding="utf-8-sig"))
    if "tree" not in data or "meta" not in data:
        raise ValueError("An Auspice v2 JSON with tree and meta is required")
    if json.loads((package / "package.json").read_text(encoding="utf-8"))["version"] != "3.2.0":
        raise ValueError("Auspice 3.2.0 required")
    license_text = (package / "LICENSE.txt").read_text(encoding="utf-8")
    credits = "\n".join(
        p.name + "\n" + p.read_text(encoding="utf-8") for p in sorted(folder.glob("*.LICENSE.txt"))
    )
    start = (folder / "index.html").read_text(encoding="utf-8").split("<script src=")[0]
    start = start.replace(
        "<head>",
        '<head><meta charset="utf-8"><meta http-equiv="Content-Security-Policy" content="'
        + POLICY
        + '"><meta name="referrer" content="no-referrer"><meta http-equiv="x-dns-prefetch-control" content="off">',
    )
    start = start.replace("<html>", '<html lang="en">')
    start = start.replace("/favicon.png", uri(package / "favicon.png"))
    start = start.replace(
        "<title>auspice</title>", "<title>" + html.escape(data["meta"].get("title", name)) + "</title>"
    )
    hooktext = Path(hook).read_text(encoding="utf-8-sig") if hook else ""
    inserted = (
        '<script type="application/json" id="auspice-dataset">'
        + json_text(data)
        + "</script>\n"
        + script("window.SCAN_NAME=" + json_text(name) + ";\n" + ADAPTER)
        + hooktext
        + "\n"
    )
    start = start.replace("</head>", inserted + "</head>")
    files = [
        next(folder.glob("auspice.runtime.*.js")),
        next(folder.glob("auspice.polyfills.*.js")),
        *sorted(folder.glob("auspice.chunk.*.js")),
        next(folder.glob("auspice.main.*.js")),
    ]
    with Path(dest).open("w", encoding="utf-8", newline="\n") as out:
        out.write(start)
        out.write(
            "<!-- Nextstrain Auspice 3.2.0, AGPL-3.0-only. Offline adaptation of 2026-12-16. "
            "Embedded assets, in-memory routing and dataset loading. "
            "Upstream source https://registry.npmjs.org/auspice/-/auspice-3.2.0.tgz -->\n"
        )
        out.write(
            '<script type="text/plain" id="auspice-licenses">'
            + license_text
            + "\n"
            + credits
            + "</script>\n"
        )
        build = {
            "version": "3.2.0",
            "upstream": "https://registry.npmjs.org/auspice/-/auspice-3.2.0.tgz",
            "sha256": "08510b6af9b7340040d400d3f5916b9dc90d73f70ca0f9646f8906327aeb25f8",
            "bundle.py": Path(__file__).read_text(encoding="utf-8"),
            "hook.html": hooktext,
        }
        out.write(
            '<script type="application/json" id="offline-source">' + json_text(build) + "</script>\n"
        )
        replacements = label_replacements = panel_replacements = hover_replacements = tip_info = 0
        for p in files:
            js = p.read_text(encoding="utf-8")
            old = '.selectAll(".tip").data(t).enter().append("circle").attr("class","tip")'
            replacements += js.count(old)
            js = js.replace(
                old,
                '.selectAll(".tip").data(window.scanTipOrder(t)).enter()'
                '.append(window.scanTipElement).attr("class",function(){return this.tagName.toLowerCase()==="path"?"tip star-rep":"tip"})',
            )
            label = '.attr("class","tipLabel")'
            label_replacements += js.count(label)
            js = js.replace(label, label + ".each(window.scanTipLink)")

            js, count = re.subn(
                r'r\.createElement\(\w+\.\w+,\{node:(\w+),geneSortFn:\w+,isTip:\w+,observedMutations:\w+\}\)',
                r'window.scanChanges(r,\1)', js,
            )
            panel_replacements += count
            js, count = re.subn(
                r'r\.createElement\(\w+,\{node:(\w+),geneSortFn:\w+,observedMutations:\w+,proteinOnly:\w+,t:\w+\}\)',
                r'window.scanHover(r,\1)', js,
            )
            hover_replacements += count
            js, count = re.subn(
                r'r\.createElement\("div",\{style:(\w+\.vS\.tooltipHeading)\},'
                r'(\(0,\w+\.E\)\(\w+,(\w+),(\w+),!1\))\),'
                r'\4!==\w+\.Uf&&r\.createElement\(\w+,\{name:"Node name:",value:\3\.name\}\)',
                r'window.scanTipInfo(r,\3,\4,\2,\1)', js,
            )
            tip_info += count
            js = re.sub(
                r'(isTerminal:!0\}\),)(r\.createElement\(\w+,\{node:\w+,colorBy:(\w+),'
                r'colorByConfidence:\w+,colorScale:\w+,colorings:\w+\}\))',
                r'\1!["species","host","genotype","ictv","isolate","representative","group","country","collection_date","sample_type"].includes(\3)&&\2', js,
            )
            js = js.replace(
                '["author","div","num_date","gisaid_epi_isl","genbank_accession","accession","url"]',
                '["author","div","num_date","gisaid_epi_isl","genbank_accession","accession","url",'
                '"sample_type","isolation_source","tissue_type","specimen_ref_ids","biosample","bioproject","biosample_source","biosample_tissue","specimen_version"]',
            )

            js = re.sub(
                r'\b[\w$]+\.p\+"([0-9a-f]{20}\.(?:woff2?|png|svg))"',
                lambda m: '"' + uri(folder / m.group(1)) + '"',
                js,
            )

            js = js.replace("window.location.", "window.__scanLocation.")
            js = js.replace("window.history.", "window.__scanHistory.")

            js = js.replace(
                'year:"2017",href:"https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5758920/"',
                'year:"2018",href:"https://doi.org/10.1093/ve/vex042"',
            )
            js = js.replace(
                '"Showing {{x}} of {{y}} genomes":"Showing {{x}} of {{y}} genomes"',
                '"Showing {{x}} of {{y}} genomes":"Showing {{x}} of {{y}} ORF1 sequences"',
            )
            js = js.replace('"Data updated":"Data updated"', '"Data updated":"Tree built on"')
            js = js.replace(
                'placeholder:"Type filter query here..."', 'placeholder:"Search accessions or traits"'
            )
            js = js.replace('label:"Sample Name"', 'label:"Accession"')
            js = js.replace('value:e,label:(null===(n=t[e]||{})',
                            'value:e,label:"isolate"===e?"Isolate":(null===(n=t[e]||{})')

            js = re.sub(
                r"(r=\.65\*Math\.max\.apply\(Math,.*?\*([oi]))\}return r\}function ee\(e\)",
                r"\1+7.2*\2}return Math.max(r,window.innerWidth>640?89:72)}function ee(e)",
                js,
            )
            js = js.replace('t("Filtered to")+" "', '" "+t("Filtered to")+" "')
            js = js.replace('href:"/"', 'href:""')
            out.write("<!-- " + p.name + " -->\n" + script(js))
        if (replacements, label_replacements, panel_replacements, hover_replacements, tip_info) != (2, 2, 2, 2, 2):
            raise ValueError("Auspice tip renderer changed")
        out.write("</body></html>\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description="Build the SCANellome viewer")
    p.add_argument("tree", type=Path)
    p.add_argument("name", choices=("scanellome",))
    p.add_argument("dest", type=Path)
    p.add_argument("hook", nargs="?", type=Path)
    p.add_argument(
        "--package", type=Path, default=ROOT, help="Extracted official auspice-3.2.0 npm package"
    )
    args = p.parse_args()
    bundle(args.tree, args.name, args.dest, args.hook, args.package)
    print(args.dest, args.dest.stat().st_size)
