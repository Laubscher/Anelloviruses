"""Read explicit ORF1 CDS annotations already present in NCBI GenBank XML."""

import re


_ORF = re.compile(
    r"(?<![A-Za-z0-9])(?:orf|open[ _-]+reading[ _-]+frame)[ _-]*(\d+[a-z0-9]*)",
    re.I,
)
COLUMNS = ("genus", "accession", "status", "reason", "locations")
DECISIONS = {
    "no_orf1_annotation": "eligible",
    "orf1_not_marked_partial": "eligible",
    "partial_orf1_5prime": "excluded",
    "partial_orf1_3prime": "excluded",
    "partial_orf1_both": "excluded",
    "conflicting_orf1_annotations": "review",
}


def _orf1(feature):
    if feature.findtext("GBFeature_key") != "CDS":
        return False
    labels = " ".join(
        q.findtext("GBQualifier_value", "")
        for q in feature.findall(".//GBQualifier")
        if q.findtext("GBQualifier_name") in {"gene", "product"}
    )
    # Avoid assigning ORF10, ORF1a or a multi-ORF fusion to ORF1.
    return set(_ORF.findall(labels)) == {"1"} and not re.search(
        r"1\s*/\s*\d", labels
    )


def _flag(feature, end):
    node = feature.find("GBFeature_partial" + end)
    if node is None:
        return False
    return node.get("value", node.text or "").strip().lower() in {"1", "true"}


def _partial(feature, location):
    # GenBank partial5/partial3 refer to biological ends regardless of strand.
    # For a location-only fallback, consider outer bounds, never internal joins.
    loc = "".join(location.lower().split())
    reverse = loc.startswith("complement(")
    left = bool(re.match(r"(?:(?:complement|join|order)\()*<\d", loc))
    right = bool(re.search(r">\d+\)*$", loc))
    if reverse:
        left, right = right, left
    return _flag(feature, "5") or left, _flag(feature, "3") or right


def screen_annotation(record):
    """Return status, reason and source locations. No inference from codon_start."""
    calls, locations = set(), []
    for feature in record.findall(".//GBFeature"):
        if _orf1(feature):
            location = feature.findtext("GBFeature_location", "").strip()
            locations.append(location)
            calls.add(_partial(feature, location))
    if not calls:
        reason = "no_orf1_annotation"
    elif len(calls) > 1:
        reason = "conflicting_orf1_annotations"
    else:
        reason = {
            (False, False): "orf1_not_marked_partial",
            (True, False): "partial_orf1_5prime",
            (False, True): "partial_orf1_3prime",
            (True, True): "partial_orf1_both",
        }[calls.pop()]
    return DECISIONS[reason], reason, ";".join(locations)
