"""Immutable triangular NT blocks, reused only for unchanged within-group pairs."""
from hashlib import sha256
import json
from pathlib import Path
import re
import struct
import zlib

from . import align
from .config import GENERA, GROUPS
from .core import accession, records
from .metadata import canonical_group, fields

SCHEMA = "scanellome-nt-blocks-v1"
PAIR = struct.Struct("<HH")


def _sha(raw):
    return sha256(raw).hexdigest()


def _safe(path):
    if path.resolve() != path or not path.is_file():
        raise ValueError("Unsafe or missing nucleotide block " + str(path))
    return path.read_bytes()


def _valid(test):
    if not test:
        raise ValueError("Invalid direct nucleotide matrix")


def _group(k):
    _valid(isinstance(k, str) and re.fullmatch(r"(?:[1-7]|3[abc]|[A-HJK]|genus)", k))
    return k


def scopes(genus, files):
    """Use the union, including untranslated representatives and projected tips."""
    seen, groups = {}, {}
    for filename in ("representatives.fasta", "all_sequences.fasta"):
        for h, seq in records(files[filename].decode("ascii")):
            tags, a = fields(h), accession(h)
            _valid(tags["GENUS"] == genus)
            g = canonical_group(genus, tags["GROUP"]) if genus in GROUPS else "genus"
            _valid(seen.setdefault(a, (g, seq)) == (g, seq))
            if g != "n/a":
                groups.setdefault(_group(g), {})[a] = seq
    return groups


def offset(n, i, j):
    if i > j:
        i, j = j, i
    _valid(0 <= i < j < n)
    return PAIR.size * ((2*n-i-1)*i//2+j-i-1)


class GroupStore:
    """Read-only seed. Later measurements continue in the versioned pair archive."""
    def __init__(self, root, genus):
        if genus not in GENERA.values():
            raise ValueError("Unknown genus")
        self.root = Path(root).absolute() / "identities_nt" / genus
        self.blocks, self.rows, self.buffers = {}, {}, {}
        path = self.root / "index.json"
        if not path.exists():
            return
        index = json.loads(_safe(path))
        _valid(index["schema"] == SCHEMA and index["genus"] == genus)
        if index["method"] != align.METHOD:
            return
        self.blocks = index["groups"]
        for group, meta in self.blocks.items():
            data = _safe(self.root / (_group(group) + ".tsv"))
            _valid(_sha(data) == meta["records_sha256"])
            lines = data.decode("ascii").splitlines()
            _valid(lines[0] == "accession\tlength_nt\tsha256" and len(lines) == meta["size"] + 1)
            previous = ""
            for i, line in enumerate(lines[1:]):
                key, n, digest = line.split("\t")
                _valid(key > previous and key not in self.rows and re.fullmatch("[a-f0-9]{64}", digest)
                       and 0 < int(n) <= 32767)
                self.rows[key] = group, i, digest, int(n)
                previous = key

    def data(self, group):
        if group not in self.buffers:
            meta = self.blocks[group]
            n = meta["size"]
            size = n*(n-1)//2*PAIR.size
            raw = _safe(self.root / (_group(group) + ".ntz"))
            _valid(_sha(raw) == meta["compressed_sha256"])
            reader = zlib.decompressobj()
            value = reader.decompress(raw, size + 1)
            _valid(reader.eof and not reader.unused_data and len(value) == size
                   and _sha(value) == meta["data_sha256"])
            self.buffers[group] = value
        return self.buffers[group]

    def lookup(self, a, b, ha, hb):
        x, y = self.rows.get(a), self.rows.get(b)
        if a == b or not x or not y or x[0] != y[0] or x[2] != ha or y[2] != hb:
            return None
        g = x[0]
        pos = offset(self.blocks[g]["size"], x[1], y[1])
        m, n = PAIR.unpack_from(self.data(g), pos)
        _valid(m <= min(x[3], y[3]) and max(x[3], y[3]) <= n <= x[3]+y[3]-m)
        return m, n


def write_block(folder, group, rows, data):
    """Rows are sorted by accession. Input alignments are ordered by NT strings."""
    group = _group(group)
    _valid(list(rows) == sorted(rows) and len(data) == PAIR.size*len(rows)*(len(rows)-1)//2)
    raw = ("accession\tlength_nt\tsha256\n" + "".join(
        f"{a}\t{len(seq)}\t{_sha(seq.encode('ascii'))}\n" for a, seq in rows.items()
    )).encode('ascii')
    compressed = zlib.compress(data, 6)
    (folder / (group+".tsv")).write_bytes(raw)
    (folder / (group+".ntz")).write_bytes(compressed)
    return dict(size=len(rows), records_sha256=_sha(raw), data_sha256=_sha(data), compressed_sha256=_sha(compressed))


def write_index(folder, genus, groups):
    index = dict(schema=SCHEMA, genus=genus, method=align.METHOD,
                 format="zlib; strict upper triangle by row; uint16 LE matches, uint16 LE aligned columns",
                 groups=groups)
    (folder / "index.json").write_text(json.dumps(index, indent=2, sort_keys=True)+"\n", encoding="utf-8")
