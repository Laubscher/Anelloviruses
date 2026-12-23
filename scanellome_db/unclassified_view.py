"""Unclassified candidate listing with local, exportable review drafts."""

from base64 import b64encode
from hashlib import sha256
from html import escape
import json
from pathlib import Path
import re
from urllib.parse import quote


_SHORT_NT = 1800
_DOWNLOAD = '<a download href="Unclassified.fasta">Download FASTA</a>'
_LISTING = re.compile(r'<aside id="unclassified-candidates"[^>]*>.*?</aside>', re.S)


def _count(count):
    return f"{count:,} ORF1 " + ("sequence" if count == 1 else "sequences")


def genus_hint_text(hint):
    """Describe a provisional placement without changing an assignment or a draft."""
    if not isinstance(hint, dict) or not isinstance(hint.get("method"), str):
        return ""
    method = hint["method"]
    pending = {
        "conflict": "Conflicting genus evidence.",
        "unresolved": "No clear genus match.",
        "partial": "Check ORF1 completeness before assigning a genus.",
        "unavailable": "Genus prediction unavailable.",
    }
    if method in pending:
        return pending[method]
    if method == "clade_and_identity":
        from .unclassified_curation import current_genus_hint
        if current_genus_hint(hint).get("identity_refresh_pending"):
            method = "clade"
    evidence = {
        "clade": "Tree placement",
        "clade_and_study": "Tree and study agree",
        "clade_and_identity": "Tree and sequence identity agree",
        "study": "Reported in the study",
    }.get(method)
    genus, group = hint.get("genus"), hint.get("group")
    if not evidence or not isinstance(genus, str) or not genus:
        return ""
    label = f"Provisional genus {genus}"
    if isinstance(group, str) and group:
        label += ", group unresolved" if group == "NA" else f", group {group}"
    count = hint.get("reference_count")
    if method != "study" and type(count) is int and count > 0:
        evidence += f" ({count:,} reference{'s' if count != 1 else ''})"
    return f"{label}. {evidence}."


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
.review{display:flex;align-items:center;gap:.6rem 1rem;flex-wrap:wrap;margin-top:1rem}
.review button,.review select,.records input,.records textarea{font:inherit;border:1px solid #8ca8b7;border-radius:4px;padding:.35rem .5rem;background:white;color:inherit}
.review button{color:#066764;font-weight:650;margin-left:auto;cursor:pointer;border-color:currentColor}
.draft-help{font-size:.9rem;color:#415f76;margin:.4rem 0 .9rem}
.records{font-size:.93rem}
.review[hidden],.records tr[hidden]{display:none}
.records summary{color:#075ca4;font-weight:600;cursor:pointer}
.records label{display:block;margin-top:.4rem}
.records input,.records textarea{box-sizing:border-box;display:block;width:100%;min-width:0}
.records textarea{resize:vertical}
.records details{min-width:0}
.records td,.records th{overflow-wrap:anywhere;vertical-align:top}
@media(min-width:961px) and (max-width:1100px){.records{font-size:.875rem}}
@media(min-width:961px){
 .records th,.records td{padding:.65rem .45rem}
 .records th,.records td:nth-child(6){overflow-wrap:normal}
 .records th:first-child,.records td:nth-child(3){white-space:nowrap}
 .records td:nth-child(2){width:18%}
 .records td:nth-child(4){width:15%}
 .records td:nth-child(5){width:14%}
 .records td:last-child{width:19%}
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
 .review button{margin-left:0}
}
"""


_DRAFT = r"""
(() => {
  const rows = [...document.querySelectorAll('.records tbody tr')];
  const filter = document.getElementById('show-records');
  const status = document.getElementById('shown');
  function refresh() {
    let showing = 0;
    for (const row of rows) {
      row.hidden = (filter.value === 'short' && row.dataset.short !== 'yes') ||
                   (filter.value === 'partial' && row.dataset.partial !== 'yes');
      if (!row.hidden) showing++;
    }
    status.textContent = showing + ' of ' + rows.length + ' shown';
  }
  function fields(row) {
    return [...row.querySelectorAll('input, textarea')].map(field => field.value.trim());
  }
  for (const row of rows) {
    row.addEventListener('input', () => {
      row.querySelector('summary').textContent = fields(row).some(Boolean) ? 'Edit draft' : 'Add draft';
    });
  }
  function cell(value) {
    const text = value.replace(/[\t\r\n]+/g, ' ').trim();
    const safe = /^[=+@-]/.test(text) ? "'" + text : text;
    return safe.includes('"') ? '"' + safe.replace(/"/g, '""') + '"' : safe;
  }
  document.getElementById('export-review').addEventListener('click', () => {
    const table = [['accession', 'accession_version', 'length_nt', 'below_1800_nt',
                    'reported_partial', 'suggested_genus', 'suggested_species', 'note']];
    for (const row of rows) {
      const data = row.dataset;
      table.push([data.accession, data.version, data.length, data.short, data.partial, ...fields(row)]);
    }
    const text = table.map(values => values.map(cell).join('\t')).join('\n') + '\n';
    const url = URL.createObjectURL(new Blob([text], {type: 'text/tab-separated-values;charset=utf-8'}));
    const link = document.createElement('a');
    link.download = 'Unclassified-review.tsv';
    link.href = url;
    document.body.append(link);
    link.click();
    link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  });
  filter.addEventListener('change', refresh);
  refresh();
  document.getElementById('review-controls').hidden = false;
})();
"""


def _draft_cell(version):
    return (
        '<td data-label="Suggestion"><details><summary>Add draft</summary>'
        f'<label>Genus<input aria-label="Genus for {version}" maxlength="96" autocomplete="off"></label>'
        f'<label>Species<input aria-label="Species for {version}" maxlength="128" autocomplete="off"></label>'
        f'<label>Note<textarea aria-label="Note for {version}" rows="3" maxlength="1000" autocomplete="off"></textarea></label>'
        '</details></td>'
    )


def _interactive(rows, context):
    from .candidate_pages import _site_header
    from .visualization.render_pages import COLORS

    root = Path(__file__).parent
    styles, header = _site_header()
    offline = bool(context.get("preview"))
    logo = "../blue.png"
    scripts = []
    if offline:
        logo = "data:image/png;base64," + b64encode((root / "visualization/blue.png").read_bytes()).decode()
        public = "https://laubscher.github.io/Anelloviruses/"
        header = (header.replace("../blue.png", logo)
                  .replace('href="../index.html"', f'href="{public}index.html"')
                  .replace('href="index.html"', f'href="{public}candidates/index.html"'))
    else:
        account = ('<div id="github" class="row"><span id="githubAccount"></span>'
                   '<button id="githubSignIn" type="button">Connect GitHub</button>'
                   '<button id="githubSignOut" type="button" hidden>Disconnect</button></div>')
        header = header.replace('<div class="external">', account + '<div class="external">', 1)
        scripts.append(root / "visualization/github_auth.js")
    scripts.append(root / "visualization/orf1_evidence.js")
    scripts.append(root / "unclassified_client.js")
    script = "\n".join(path.read_text(encoding="utf-8") for path in scripts)
    payload = dict(context=context, colors=COLORS,
                   rows=[dict(row, placement=genus_hint_text(row.get("genus_hint"))) for row in rows])
    data = json.dumps(payload, separators=(",", ":"), ensure_ascii=True, allow_nan=False).replace("<", r"\u003c")
    return ((root / "unclassified.html").read_text(encoding="utf-8")
            .replace("@@CONNECT@@", "'none'" if offline else "https://api.github.com")
            .replace("@@LOGO@@", logo).replace("@@IMAGES@@", "data:" if offline else "'self' data:")
            .replace("@@SITESTYLE@@", styles).replace("@@SITEHEADER@@", header)
            .replace("@@HASH@@", b64encode(sha256(script.encode()).digest()).decode())
            .replace("@@SCRIPT@@", script).replace("@@DATA@@", data))


def render(rows, *, context=None) -> str:
    """Keep draft fields separate from the committed listing and FASTA."""
    from .candidate_pages import _page

    if context is not None:
        return _interactive(rows, context)
    if not rows:
        return _page("Unclassified", '<p class="notice">No ORF1 sequences await classification.</p>')
    columns = (("length", "Length (nt)"), ("isolate", "Isolate"), ("host", "Host"),
               ("country", "Country"), ("date", "Collection date"))
    short = sum(row["length"] < _SHORT_NT for row in rows)
    partial = sum((row.get("study") or {}).get("partial") == "1" for row in rows)
    study_column = "Study and genus" if any(row.get("genus_hint") for row in rows) else "Study label"
    body = [
        '<div class="pending"><strong>' + _count(len(rows)) + '</strong>' + _DOWNLOAD + '</div>',
        '<p>These ORF1 candidates await manual validation and are excluded from species counts. '
        'Names and genera reported by the authors are shown for context. '
        'Select an accession for GenBank or a study label for the paper.</p>',
        f'<p><strong>{short} below {_SHORT_NT:,} nt</strong> and <strong>{partial} reported as partial</strong>. '
        'Short sequences stay in the FASTA. Length alone does not establish completeness.</p>',
        '<div id="review-controls" class="review" hidden>'
        '<label>Show <select id="show-records"><option value="all">All records</option>'
        f'<option value="short">Below {_SHORT_NT:,} nt</option>'
        '<option value="partial">Reported partial</option></select></label>'
        '<span id="shown" role="status"></span><button type="button" id="export-review">Export all rows as TSV</button></div>',
        '<p class="draft-help">Suggestions stay in this tab and do not change assignments. '
        'Export before leaving. The TSV includes hidden rows.</p>',
        '<noscript>Enable JavaScript to filter records and export drafts.</noscript>',
        '<table class="records" aria-label="Unclassified ORF1 sequences"><thead><tr>'
        f'<th scope="col">Accession</th><th scope="col">{study_column}</th>',
        *(f'<th scope="col">{label}</th>' for _, label in columns),
        '<th scope="col">Suggestion</th></tr></thead><tbody>',
    ]
    for row in rows:
        version = row.get("version") or row["accession"]
        url = "https://www.ncbi.nlm.nih.gov/nuccore/" + quote(version, safe="")
        info = row.get("study")
        short_flag = "yes" if row["length"] < _SHORT_NT else "no"
        partial_flag = {"1": "yes", "0": "no"}.get((info or {}).get("partial"), "unknown")
        body.append(f'<tr data-accession="{escape(row["accession"])}" data-version="{escape(version)}" '
                    f'data-length="{row["length"]}" data-short="{short_flag}" data-partial="{partial_flag}">'
                    f'<th scope="row"><a href="{url}" target="_blank" rel="noopener noreferrer">'
                    f'{escape(version)}</a></th>')
        details = ""
        hint = genus_hint_text(row.get("genus_hint"))
        if info:
            doi = quote(info["doi"], safe="/")
            details = (f'<a href="https://doi.org/{doi}" target="_blank" rel="noopener noreferrer">'
                       f'{escape(info["study_label"])}</a>')
            if info["reported_genus"]:
                reported = "Reported genus " if hint else ""
                details += f'<small>{reported}<i>{escape(info["reported_genus"])}</i></small>'
            n = int(info["genbank_orf1_nt"])
            if info["partial"] == "1" or n != row["length"]:
                label = "a partial ORF1" if info["partial"] == "1" else "an ORF1"
                details += f'<small class="caution">GenBank reports {label} of {n:,} nt. Check completeness.</small>'
        if hint:
            details += f'<small>{escape(hint)}</small>'
        body.append(f'<td data-label="{study_column}"><div>{details or "—"}</div></td>')
        for field, label in columns:
            value = row.get(field)
            text = f"{value:,}" if field == "length" else escape(str(value or "—"))
            if field == "host" and row.get("sample_type"):
                text += '<small>Sample type &nbsp; ' + escape(row["sample_type"]) + '</small>'
            if field == "length" and short_flag == "yes":
                text = f'<span>{text}<small class="caution">Short</small></span>'
            body.append(f'<td data-label="{label}">{text}</td>')
        body.append(_draft_cell(escape(version)) + '</tr>')
    body.append('</tbody></table><script>' + _DRAFT + '</script>')
    page = _page("Unclassified", "".join(body)).replace("</style>", _STYLES + "</style>", 1)
    digest = b64encode(sha256(_DRAFT.encode()).digest()).decode()
    return page.replace("default-src 'none';", f"default-src 'none'; script-src 'sha256-{digest}';", 1)
