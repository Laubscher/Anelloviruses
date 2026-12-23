"""Write a local, read-only report from the mirror taxonomy audit TSV."""

import base64
import csv
from hashlib import sha256
import json
from pathlib import Path


COLUMNS = (
    "accession", "reported_genus", "host_class", "ictv_genus", "suggested_genus",
    "scope", "status", "reason", "evidence", "selection", "attention", "source_genus",
)


def _rows(tsv):
    with tsv.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, None) != list(COLUMNS):
            raise ValueError("Expected the mirror taxonomy metadata columns")
        for row in reader:
            if (len(row) != len(COLUMNS) or not row[0].strip()
                    or row[5] not in {"catalogue", "external", "unresolved"}):
                raise ValueError(f"Invalid mirror audit metadata on line {reader.line_num}")
            yield row


def write_view(output: Path, tsv: Path):
    """Embed only the fixed metadata schema in a standalone HTML file."""
    if output.resolve() == tsv.resolve():
        raise ValueError("The report cannot overwrite its input")
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    for tag in ("style", "script"):
        content = template.split(f"<{tag}>", 1)[1].split(f"</{tag}>", 1)[0]
        digest = base64.b64encode(sha256(content.encode()).digest()).decode("ascii")
        template = template.replace(f"__{tag.upper()}_HASH__", digest)
    payload = json.dumps({"fields": COLUMNS, "rows": list(_rows(tsv))}, separators=(",", ":"))
    # HTML recognizes closing tags even in a non-executable JSON script block.
    page = template.replace("__AUDIT_DATA__", payload.replace("<", r"\u003c"))
    output.write_text(page, encoding="utf-8", newline="\n")
