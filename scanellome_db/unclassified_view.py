"""Read-only candidate listing for records awaiting a taxonomic assignment."""

from html import escape
import re
from urllib.parse import quote


_DOWNLOAD = '<a download href="Unclassified.fasta">Download FASTA</a>'
_LISTING = re.compile(r'<aside id="unclassified-candidates"[^>]*>.*?</aside>', re.S)


def _count(count):
    return f"{count:,} ORF1 " + ("sequence" if count == 1 else "sequences")


def link(document: str, count: int) -> str:
    """Update the catalogue link without altering the existing genus table."""
    summary = _count(count) + " awaiting manual classification" if count else "No pending sequences"
    block = (
        '<aside id="unclassified-candidates" style="display:flex;flex-wrap:wrap;align-items:center;'
        'gap:.5rem 1rem;padding:1rem;margin:1rem 0;background:#e7f3f2;border-left:4px solid #066764">'
        '<strong><a href="unclassified.html">Unclassified</a></strong>'
        f'<span style="flex:1 1 16rem">{summary}</span>'
        + (_DOWNLOAD if count else "") + '</aside>'
    )
    if _LISTING.search(document):
        return _LISTING.sub(block, document, count=1)
    heading = re.search(r"</h1\s*>", document, re.I)
    if heading:
        pos = heading.end()
    else:
        table = re.search(r"<table\b", document, re.I)
        if not table:
            return document
        pos = table.start()
    return document[:pos] + block + document[pos:]


_STYLES = """
.pending{display:flex;flex-wrap:wrap;align-items:center;gap:1rem;padding:1rem;background:#e7f3f2}
.pending strong{flex:1 1 auto}
.pending a{background:#066764;color:white;font-weight:600;padding:.55rem 1rem;border-radius:5px}
.records{font-size:.93rem}
.records td,.records th{overflow-wrap:anywhere;vertical-align:top}
@media(min-width:961px){
 .records th:first-child,.records td:nth-child(3),.records td:nth-child(6),.records td:last-child{white-space:nowrap}
 .records td:nth-child(2){width:22%}
 .records td:nth-child(4){width:19%}
}
.records tbody tr:hover{background:#f3f8fa}
.records td:nth-child(3){text-align:right;font-variant-numeric:tabular-nums}
.records small{display:block;color:#415f76}
.records .caution{color:#924508;font-weight:600}
@media(max-width:960px){
 .records,.records tbody,.records tr,.records th{display:block}
 .records thead{position:absolute;width:1px;height:1px;overflow:hidden;clip-path:inset(50%)}
 .records tbody th{background:#eef4f7}
 .records td{display:grid;grid-template-columns:7.5rem 1fr;gap:.5rem;padding:.35rem .7rem;border:0}
 .records td:nth-child(3){text-align:left}
 .records td::before{content:attr(data-label);color:#415f76}
 .records tr{margin-bottom:1rem}
}
"""


def render(rows) -> str:
    """Render a static page next to the Candidates index and the FASTA."""
    from .candidate_pages import _page

    if not rows:
        return _page("Unclassified", '<p class="notice">No ORF1 sequences await classification.</p>')
    columns = (("length", "Length (nt)"), ("isolate", "Isolate"), ("host", "Host"),
               ("country", "Country"), ("date", "Collection date"))
    body = [
        '<div class="pending"><strong>' + _count(len(rows)) + '</strong>' + _DOWNLOAD + '</div>',
        '<p>These ORF1 candidates await manual validation and are excluded from species counts. '
        'Names and genera reported by the authors are shown for context. '
        'Select an accession for GenBank or a study label for the paper.</p>',
        '<table class="records" aria-label="Unclassified ORF1 sequences"><thead><tr>'
        '<th scope="col">Accession</th><th scope="col">Study label</th>',
        *(f'<th scope="col">{label}</th>' for _, label in columns),
        '</tr></thead><tbody>',
    ]
    for row in rows:
        version = row.get("version") or row["accession"]
        url = "https://www.ncbi.nlm.nih.gov/nuccore/" + quote(version, safe="")
        body.append(f'<tr><th scope="row"><a href="{url}" target="_blank" rel="noopener noreferrer">'
                    f'{escape(version)}</a></th>')
        info = row.get("study")
        if info:
            doi = quote(info["doi"], safe="/")
            details = (f'<a href="https://doi.org/{doi}" target="_blank" rel="noopener noreferrer">'
                       f'{escape(info["study_label"])}</a>')
            if info["reported_genus"]:
                details += f'<small><i>{escape(info["reported_genus"])}</i></small>'
            n = int(info["genbank_orf1_nt"])
            if info["partial"] == "1" or n != row["length"]:
                label = "a partial ORF1" if info["partial"] == "1" else "an ORF1"
                details += f'<small class="caution">GenBank reports {label} of {n:,} nt. Check completeness.</small>'
            body.append('<td data-label="Study label"><div>' + details + '</div></td>')
        else:
            body.append('<td data-label="Study label">—</td>')
        for field, label in columns:
            value = row.get(field)
            text = f"{value:,}" if field == "length" else escape(str(value or "—"))
            body.append(f'<td data-label="{label}">{text}</td>')
        body.append('</tr>')
    body.append('</tbody></table>')
    return _page("Unclassified", "".join(body)).replace("</style>", _STYLES + "</style>", 1)
