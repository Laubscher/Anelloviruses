"""Read specimen descriptions and bibliographic credits from a GenBank GBSeq."""

from datetime import date
import re

from .sample_metadata import MISSING


# Match whole descriptions only. An unrecognised or mixed sample has no colour label.
_LABELS = {
    "Plasma": ("blood plasma", "healthy plasma", "hepatitis infected plasma"), "Serum": ("blood serum",),
    "Whole blood": (), "Blood": ("peripheral blood",), "Cord blood": (),
    "PBMC": ("pbmcs", "peripheral blood mononuclear cells"),
    "Saliva": (), "Urine": (), "Semen": (), "Breast milk": ("human milk",),
    "Stool": ("stools", "feces", "faeces", "fecal", "faecal"),
    "Swab": (), "Oral swab": ("mouth swab",), "Buccal swab": (),
    "Nasal swab": (), "Nasopharyngeal swab": ("nasal pharyngeal swab",), "Oropharyngeal swab": (),
    "Oral specimen": ("oral",), "Vaginal specimen": ("vaginal",),
    "Cervicovaginal specimen": (), "Alveolar lavage": ("alveolar lavage fluids",),
    "Amniotic fluid": (), "Oral and nasal swab": (), "Skin swab": (), "Anal swab": (),
    "Throat swab": (), "Rectal swab": (), "Vaginal swab": (),
    "Cerebrospinal fluid": ("csf",), "Bronchoalveolar lavage": ("bal", "balf", "bronchoalveolar lavage fluid"),
    "Sputum": (), "Bone marrow": (), "Lymph node": (), "Tonsil": ("tonsils",),
    "Liver": ("liver tissue",), "Lung": ("lung tissue",), "Kidney": ("kidney tissue",),
    "Spleen": ("spleen tissue",), "Skin": ("skin tissue",), "Brain": ("brain tissue",),
}
_LOOKUP = {x.casefold(): label for label, synonyms in _LABELS.items() for x in (label, *synonyms)}
_LINKS = {"biosample": r"SAM(?:N|D|EA)[0-9]+", "bioproject": r"PRJ(?:NA|EB|DB)[0-9]+"}


def _text(value):
    text = " ".join((value or "").split())
    return text if text.isprintable() and "@" not in text else ""


def _label(value):
    key = value.casefold().replace("-", " ").removesuffix(" sample")
    if key in _LOOKUP:
        return _LOOKUP[key]
    key = key.removeprefix("human ").removeprefix("homo sapiens ")
    if re.fullmatch(r"blood sample [a-z]+[0-9]+ [0-9]+", key):
        return "Blood"
    # An explicit material followed by a donor description is still the same material.
    key = re.split(r" from (?:children|patients?|donors?) with ", key, maxsplit=1)[0]
    return _LOOKUP.get(key, "")


def _submission_date(journal):
    match = re.match(r"Submitted\s*\(([0-9]{1,2})-([A-Za-z]{3})-([0-9]{4})\)", journal, re.I)
    if match:
        try:
            months = "jan feb mar apr may jun jul aug sep oct nov dec".split()
            return date(int(match[3]), months.index(match[2].lower()) + 1, int(match[1])).isoformat()
        except ValueError:
            pass
    return ""


def _xrefs(node):
    for ref in node.findall(".//GBXref"):
        yield _text(ref.findtext("GBXref_dbname")).casefold(), _text(ref.findtext("GBXref_id"))


def _reference(ref):
    title = _text(ref.findtext("GBReference_title"))
    journal = ref.findtext("GBReference_journal", "").strip()
    if title.casefold() == "direct submission" or journal.casefold().startswith("submitted"):
        kind = "submission"
    elif journal.casefold().startswith("patent"):
        kind = "patent"
    elif journal.casefold().startswith("unpublished") or not journal:
        kind = "unpublished"
    else:
        kind = "publication"
    pmid = _text(ref.findtext("GBReference_pubmed"))
    doi = next((v for k, v in _xrefs(ref) if k == "doi" and re.fullmatch(r"10\.[0-9]{4,9}/\S+", v)), "")
    return {
        "authors": [name for a in ref.findall(".//GBAuthor") if (name := _text(a.text))],
        "consortium": _text(ref.findtext("GBReference_consortium")),
        "title": title, "kind": kind,
        "journal": "" if kind == "submission" else _text(journal),
        "submission_date": _submission_date(journal) if kind == "submission" else "",
        "pubmed": pmid if re.fullmatch("[1-9][0-9]*", pmid) else "", "doi": doi,
    }


def parse_specimen(record):
    """Keep the original source descriptions even when a short label is ambiguous."""
    version = record.findtext("GBSeq_accession-version", "").strip()
    if len(version) > 64 or not re.fullmatch(r"[A-Z][A-Z0-9_]*[0-9]\.[1-9][0-9]*", version):
        raise ValueError("Expected a versioned GenBank accession")
    source = {"isolation_source": [], "tissue_type": []}
    links = {key: [] for key in _LINKS}

    def add_link(key, value):
        key, value = key.casefold(), value.strip().upper()
        if key in links and re.fullmatch(_LINKS[key], value) and value not in links[key]:
            links[key].append(value)

    add_link("bioproject", record.findtext("GBSeq_project", ""))
    for node in record.findall("GBSeq_xrefs"):
        for key, value in _xrefs(node):
            add_link(key, value)
    for feature in record.findall(".//GBFeature"):
        if feature.findtext("GBFeature_key") != "source":
            continue
        for qualifier in feature.findall(".//GBQualifier"):
            key = qualifier.findtext("GBQualifier_name")
            value = _text(qualifier.findtext("GBQualifier_value"))
            if key == "db_xref":
                name, _, identifier = value.partition(":")
                add_link(name, identifier)
            elif (key in source and value not in source[key]
                  and value.partition(":")[0].strip().casefold() not in MISSING):
                source[key].append(value)

    labels = {_label(value) for values in source.values() for value in values}
    return {
        "accession_version": version, **source, **links,
        "sample_type": labels.pop() if len(labels) == 1 else "",
        "references": [_reference(ref) for ref in record.findall(".//GBReference")],
    }
