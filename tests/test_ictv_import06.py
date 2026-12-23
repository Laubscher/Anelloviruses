"""Synthetic, metadata-only checks of the offline VMR importer."""
import csv
from hashlib import sha256
from importlib.resources import files
from io import StringIO
import json

import pytest

from tools import import_ictv_anelloviridae as vmr

HEADER = ("Species", "Extra", "Genus", "Family", "Virus GENBANK accession", "Exemplar or additional isolate")
EXAMPLE = ("Testvirus test1", "ignored", "Testvirus", "Anelloviridae", "AB123456.2", "E")


def test_exact_family_exemplars_only_and_stable_provenance():
    outside = ("Otherhandvirus test2", "", "Otherhandvirus", "Anelloviridae", "XY345678", "E")
    rows = vmr.extract([HEADER, EXAMPLE, (*EXAMPLE[:-1], "A"),
                        (*EXAMPLE[:3], "Otherfamily", "AB123457", "E"), outside])
    assert rows == [("Otherhandvirus", "Otherhandvirus test2", "XY345678", vmr.VERSION),
                    ("Testvirus", "Testvirus test1", "AB123456", vmr.VERSION)]
    files = vmr.render(rows)
    assert files == vmr.render(vmr.extract([HEADER, outside, EXAMPLE]))
    raw = files[vmr.OUTPUT]
    table = list(csv.reader(StringIO(raw.decode()), delimiter="\t"))
    assert table == [["genus", "species", "accession", "version"], *map(list, rows)]
    metadata = json.loads(files[vmr.PROVENANCE])
    assert metadata["sha256"] == sha256(raw).hexdigest()
    assert metadata["source_sha256"] == vmr.SOURCE_SHA256
    assert metadata["exemplars"] == metadata["genera"] == 2


@pytest.mark.parametrize("fixture", [
    [HEADER], [HEADER[1:], EXAMPLE], [HEADER + ("Family",), EXAMPLE],
    [HEADER, EXAMPLE[:-1]], [HEADER, EXAMPLE, EXAMPLE],
    [HEADER, EXAMPLE, ("Testvirus test2", *EXAMPLE[1:4], "AB123456.7", "E")],
    [HEADER, EXAMPLE, (*EXAMPLE[:4], "AB123457", "E")],
    [HEADER, ("Wrongvirus test1", *EXAMPLE[1:])],
    [HEADER, (*EXAMPLE[:4], "AB123456;AB123457", "E")],
    [HEADER, (*EXAMPLE[:4], None, "E")],
])
def test_reject_ambiguous_or_empty_input(fixture):
    with pytest.raises(ValueError):
        vmr.extract(fixture)


def test_check_source_fingerprint_before_opening_workbook(tmp_path):
    path = tmp_path / (vmr.VERSION + ".xlsx")
    path.write_bytes(b"Unexpected workbook content")
    with pytest.raises(ValueError, match="Expected the official"):
        vmr.generate(path)


def test_packaged_catalogue_matches_pinned_provenance():
    package = files("scanellome_db")
    metadata = json.loads(package.joinpath(vmr.PROVENANCE).read_bytes())
    assert metadata["file"] == vmr.OUTPUT
    assert metadata["version"] == vmr.VERSION
    assert metadata["source_sha256"] == vmr.SOURCE_SHA256
    assert sha256(package.joinpath(vmr.OUTPUT).read_bytes()).hexdigest() == metadata["sha256"]
