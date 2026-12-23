"""Metadata and acknowledgements for versioned accessions displayed on the site."""

from collections import defaultdict
import csv
from html import escape
from io import StringIO
import re
from urllib.parse import quote


_FIELDS = ("isolate", "host", "country", "collection_date", "sample_type",
           "isolation_source", "tissue_type", "biosample", "bioproject", "biosample_source", "biosample_tissue")
_KINDS = {"publication": "Publication", "study": "Linked study", "unpublished": "Unpublished work",
          "patent": "Patent", "submission": "Direct submission"}
_NCBI = "https://www.ncbi.nlm.nih.gov/nuccore/"


def _text(value):
    return " ".join(str(value or "").split())


def _tsv(rows):
    def cell(value):
        text = _text(value)
        return "'" + text if text.lstrip("\ufeff ").startswith(("=", "+", "-", "@")) else text

    stream = StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerows([cell(v) for v in row] for row in rows)
    return stream.getvalue().encode("utf-8")


def _citation(ref):
    kind = ref["kind"]
    item = {k: _text(ref.get(k)) for k in ("title", "consortium", "journal", "pubmed", "doi", "submission_date")}
    item["kind"] = kind
    item["authors"] = " | ".join(_text(x) for x in ref.get("authors", []))
    if kind == "submission" or item["journal"].lower().startswith("submitted"):
        item["journal"] = ""
    if not re.fullmatch(r"10\.[0-9]{4,9}/\S+", item["doi"]):
        item["doi"] = ""
    if not re.fullmatch("[1-9][0-9]*", item["pubmed"]):
        item["pubmed"] = ""
    return item


def _collect(records):
    samples, refs = {}, {}
    links, origins = defaultdict(set), defaultdict(set)
    for record in records:
        data = record["json"]
        credits = data.get("specimen_references", {})
        pending = [data["tree"]]
        while pending:
            node = pending.pop()
            if node.get("children"):
                pending.extend(node["children"])
                continue
            attrs = node.get("node_attrs", {})
            version = attrs.get("specimen_version", {}).get("value", "")
            if (not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*", version)
                    or node["name"] not in (version, version.partition(".")[0])):
                continue
            sample = samples.setdefault(version, defaultdict(set))
            if record.get("name"):
                sample["tree_genus"].add(record["name"])
            for field in _FIELDS:
                value = _text(attrs.get(field, {}).get("value"))
                if value and value != "NA":
                    sample[field].add(value)
            for key in attrs.get("specimen_ref_ids", {}).get("value", "").split():
                ref = credits.get(key, {})
                if not re.fullmatch("[a-fA-F0-9]+", key) or ref.get("kind") not in _KINDS:
                    continue
                item = _citation(ref)
                group = key
                if item["kind"] in ("publication", "study"):
                    group = item["doi"].casefold() or ("pmid:" + item["pubmed"] if item["pubmed"] else key)
                origins[group].add("SCANellome" if item["kind"] == "study" else "GenBank")
                if ref.get("curated") is True:
                    origins[group].add("SCANellome")
                links[group].add(version)
                # Prefer the most complete citation, independent of tree traversal order.
                score = (item["kind"] == "publication", sum(map(bool, item.values())), key)
                if group not in refs or score > refs[group][0]:
                    refs[group] = score, item

    citations = []
    for group, ((_, _, key), item) in refs.items():
        for version in links[group]:
            samples[version]["reference_ids"].add(key)
        item.update(reference_id=key, source=" | ".join(sorted(origins[group])),
                    accession_count=len({v.partition(".")[0] for v in links[group]}),
                    example=min(links[group]))
        citations.append(item)
    citations.sort(key=lambda r: (r["kind"] == "submission", -r["accession_count"], r["reference_id"]))
    return samples, citations


def _entry(item):
    ref = {k: escape(str(v)) for k, v in item.items()}
    authors = " — ".join(filter(None, (ref["authors"], ref["consortium"])))
    if len(authors) > 150:
        authors = f'<details><summary>Full credit list</summary>{authors}</details>'
    details = ref["submission_date"] if ref["kind"] == "submission" else ref["journal"]
    title = ref["title"] or _KINDS[item["kind"]]
    example = ref["example"]
    links = [f'<a href="{_NCBI}{example}">GenBank {example}</a>']
    if ref["doi"]:
        links.append(f'<a href="https://doi.org/{quote(item["doi"], safe="/")}">DOI</a>')
    if ref["pubmed"]:
        links.append(f'<a href="https://pubmed.ncbi.nlm.nih.gov/{ref["pubmed"]}/">PubMed</a>')
    return (f'<tr id="ref-{ref["reference_id"]}"><td><strong>{title}</strong>'
            f'<div>{authors}</div><div>{details}</div><small>{_KINDS[item["kind"]]} — {ref["source"]}</small>'
            f'<div>{" &nbsp; ".join(links)}</div></td><td>{item["accession_count"]:,}</td></tr>')


def _page(prefix, samples, citations):
    from .candidate_pages import _page as site_page

    scope = "candidate trees and Unclassified list" if prefix == "candidates" else "published trees"
    body = (f'<p>We thank the teams who submitted and described the sequences in the {scope}. '
            f'The downloads cover {len(samples):,} versioned records with linked metadata. '
            'Repeated appearances across trees count once per accession and reference.</p>'
            '<p class="downloads"><a download href="metadata.tsv">Sample metadata (TSV)</a>'
            '<a download href="references.tsv">References (TSV)</a></p>'
            '<p>Match <code>reference_ids</code> in the sample table to <code>reference_id</code> '
            'in the references table. Each GenBank link opens one example record.</p>')
    for submission, title in ((False, "Studies and other works"), (True, "GenBank submitters")):
        rows = [_entry(r) for r in citations if (r["kind"] == "submission") == submission]
        if rows:
            body += (f'<h2>{title}</h2><table><thead><tr><th scope="col">Credit and source</th>'
                     '<th scope="col">Accessions</th></tr></thead><tbody>' + "".join(rows) + '</tbody></table>')
    styles = ('.downloads{display:flex;flex-wrap:wrap;gap:.8rem;background:#e7f3f2;padding:1rem}'
              '.downloads a,summary{color:#066764;font-weight:600}summary{cursor:pointer}'
              'td:first-child{overflow-wrap:anywhere}td:last-child,th:last-child{text-align:right}'
              'small{color:#415f76}h2{margin-top:2rem;font-size:1.2rem}')
    html = site_page("References & acknowledgements", body).replace("</style>", styles + "</style>", 1)
    if prefix == "phylogeny":
        html = html.replace('aria-current="page" href="index.html">Candidates',
                            'href="../candidates/index.html">Candidates', 1)
    return html.encode("utf-8")


def report_files(records, prefix):
    """Return optional static downloads and a credits page for one catalogue."""
    if prefix not in ("candidates", "phylogeny"):
        raise ValueError("Unknown tree catalogue")
    samples, refs = _collect(records)
    if not samples:
        return {}
    fields = ("tree_genus", *_FIELDS)
    metadata = [("accession_version", *fields, "reference_ids", "genbank_url")]
    for version, row in sorted(samples.items()):
        metadata.append((version, *(" | ".join(sorted(row[k])) for k in fields),
                         " ".join(sorted(row["reference_ids"])), _NCBI + version))
    columns = ("reference_id", "kind", "source", "accession_count", "authors", "consortium",
               "title", "journal", "submission_date", "pubmed", "doi", "example")
    return {
        f"{prefix}/metadata.tsv": _tsv(metadata),
        f"{prefix}/references.tsv": _tsv([columns, *([r[k] for k in columns] for r in refs)]),
        f"{prefix}/references.html": _page(prefix, samples, refs),
    }
