"""Produce a self-contained, read-only viewer for measured identity pairs."""

from array import array
import base64
import csv
from hashlib import sha256
import json
from pathlib import Path


COLUMNS = (
    "accession_a", "accession_b", "group_a", "group_b", "species_a", "species_b",
    "role_a", "role_b", "matches", "denominator", "identity_pct", "sha256_a", "sha256_b", "status",
)


def _data(pairs_tsv):
    # Store metadata once per accession. Numeric columns stay compact until serialization.
    indices, records = {}, []
    columns = {key: array("I") for key in ("left", "right", "matches", "denominator", "incomplete", "micropct")}

    def index(accession, group, species, role, digest):
        if not accession or role not in ("member", "representative"):
            raise ValueError(f"Invalid accession or role for {accession!r}")
        record = [accession, group, species, role, digest]
        key = indices.setdefault(accession, len(records))
        if key == len(records):
            records.append(record)
        elif records[key] != record:
            raise ValueError(f"Inconsistent identity metadata for {accession}")
        return key

    with pairs_tsv.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if next(reader, []) != list(COLUMNS):
            raise ValueError("Unexpected identity TSV header")
        for a, b, ga, gb, sa, sb, ra, rb, m, n, pct, ha, hb, status in reader:
            matches, denominator = int(m), int(n)
            if (a == b or not 0 <= matches <= denominator or denominator <= 0
                    or not 0 <= float(pct) <= 100 or status not in ("verified", "incomplete_panel")):
                raise ValueError(f"Invalid identity pair at line {reader.line_num}")
            columns["left"].append(index(a, ga, sa, ra, ha))
            columns["right"].append(index(b, gb, sb, rb, hb))
            columns["matches"].append(matches)
            columns["denominator"].append(denominator)
            # The source uses six decimal places. Store millionths without per-pair strings.
            columns["micropct"].append(round(float(pct) * 1_000_000))
            columns["incomplete"].append(status == "incomplete_panel")
    return {"records": records, **columns}


def _json(value):
    # A script data block is parsed as raw text by HTML, even for application/json.
    return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")


def write_view(output: Path, pairs_tsv: Path, *, genus: str, version: str, method: dict,
               state_sha256: str, stale: bool = False):
    """Write an offline viewer without copying pair data into executable JavaScript."""
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    script = template.split("<script>", 1)[1].split("</script>", 1)[0]
    digest = base64.b64encode(sha256(script.encode()).digest()).decode("ascii")
    head, tail = template.replace("__SCRIPT_HASH__", digest).split("__PAIR_DATA__")
    data = dict(genus=genus, version=version, method=method, state=state_sha256, stale=stale,
                fields=COLUMNS, **_data(pairs_tsv))
    with output.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(head + "{")
        for i, (key, value) in enumerate(data.items()):
            if i:
                stream.write(",")
            stream.write(_json(key) + ":")
            stream.write(_json(value.tolist() if isinstance(value, array) else value))
        stream.write("}" + tail)
