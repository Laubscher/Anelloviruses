"""Portable pairwise identity snapshots. Git versions the TSV files, never SQLite.

The local working index joins measured, unordered accession pairs to exact
sequence digests. A page is data only, including on the privileged runner.
"""
from contextlib import ExitStack
import csv
from hashlib import sha256
from io import StringIO
from itertools import islice
import json
import os
from pathlib import Path
import re
import sqlite3
from tempfile import TemporaryDirectory

from . import align
from .config import GENERA
from .core import accession, digest, records, write_tsv
from .metadata import canonical_group as _bucket, fields, version
from .identity_view import COLUMNS, write_view

SCHEMA = "scanellome-pairwise-v1"
RECORDS = ("accession", "sha256", "length_nt", "group", "species", "role", "status")
PAIR = ("accession_a", "accession_b", "matches", "denominator", "identity_pct")
PAGE = 50000
REPORT = 500000
HEX = re.compile(r"[a-f0-9]{64}")
PAGE_FILE = re.compile(r"pairs-[0-9]{5}\.tsv")
FIXED = ("index.json", "records.tsv")


def _require(test, message):
    if not test:
        raise ValueError(message)


def _hash(data):
    return sha256(data).hexdigest()


def method_hash(method):
    return _hash(json.dumps(method, sort_keys=True, separators=(",", ":")).encode())


def _known(name):
    return name in FIXED or PAGE_FILE.fullmatch(name)


def _folder(repo, genus):
    _require(genus in GENERA.values(), "Unknown identity genus")
    folder = Path(repo).absolute() / "identities" / genus
    _require(folder.resolve() == folder, "Unsafe identity directory")
    return folder


def _safe(path):
    if path.is_symlink() or not path.is_file() or path.resolve() != path.absolute():
        raise ValueError("Expected a regular file for " + str(path))
    return path


def tracked_files(root):
    for genus in GENERA.values():
        folder = _folder(root, genus)
        if folder.exists():
            for file in folder.iterdir():
                if _known(file.name):
                    yield _safe(file)


def _page(i):
    return f"pairs-{i:05d}.tsv"


def _validate_index(index, genus):
    keys = {"schema", "genus", "target_version", "state_sha256", "method", "method_sha256",
            "record_count", "pair_count", "records_sha256", "pages"}
    _require(isinstance(index, dict) and set(index) == keys and index["schema"] == SCHEMA
             and index["genus"] == genus and isinstance(index["method"], dict)
             and method_hash(index["method"]) == index["method_sha256"]
             and all(isinstance(index[k], str) and HEX.fullmatch(index[k])
                     for k in ("state_sha256", "records_sha256"))
             and isinstance(index["target_version"], str) and bool(version(index["target_version"]))
             and all(type(index[k]) is int and index[k] >= 0 for k in ("pair_count", "record_count"))
             and isinstance(index["pages"], dict)
             and len(index["pages"]) == (index["pair_count"] + PAGE - 1) // PAGE <= 100000
             and all(_page(i) in index["pages"] and isinstance(h, str) and HEX.fullmatch(h)
                     for i, h in enumerate(index["pages"].values())), "Invalid identity index for " + genus)
    return index


def read_index(repo, genus):
    folder = _folder(repo, genus)
    index = _validate_index(json.loads(_safe(folder / "index.json").read_bytes()), genus)
    _require({x.name for x in folder.iterdir()} == {*FIXED, *index["pages"]},
             "Missing or unexpected files in " + str(folder))
    return index


def _rows(data, expected, header):
    _require(_hash(data) == expected, "Identity file checksum mismatch")
    reader = csv.reader(StringIO(data.decode("utf-8"), newline=""), delimiter="\t", strict=True)
    _require(next(reader, None) == list(header), "Invalid identity TSV header")
    yield from reader


def _read_records(data, index):
    table = {}
    for key, sha, length, group, species, role, status in _rows(data, index["records_sha256"], RECORDS):
        _require(key == accession(key) and key not in table and HEX.fullmatch(sha)
                 and length.isdecimal() and int(length) >= 6 and int(length) % 3 == 0
                 and role in ("member", "representative") and status in ("verified", "incomplete_panel")
                 and all(x and x.isprintable() and x[0] not in "=+-@" for x in (species, group)),
                 "Invalid record in identity snapshot")
        table[key] = (sha, int(length), group, species, role, status)
    _require(len(table) == index["record_count"], "Identity record count mismatch")
    return table


def _pct(m, n):
    return f"{100 * m / n:.6f}"


def _pairs(index, table, read):
    last = None
    seen = 0
    for i in range(len(index["pages"])):
        key = _page(i)
        for a, b, matches, denominator, percent in _rows(read(key), index["pages"][key], PAIR):
            m, n = int(matches), int(denominator)
            if (a >= b or a not in table or b not in table or (last and (a, b) <= last)
                    or _bucket(index["genus"], table[a][2]) != _bucket(index["genus"], table[b][2])
                    or not 0 <= m <= min(table[a][1], table[b][1])
                    or not max(table[a][1], table[b][1]) <= n <= table[a][1] + table[b][1] - m
                    or (index["method"].get("revision") == "2026-10-21-protein1"
                        and n != max(table[a][1], table[b][1]))
                    or str(m) != matches or str(n) != denominator or percent != _pct(m, n)):
                raise ValueError("Invalid identity counts or pair order in " + key)
            last = a, b
            seen += 1
            yield a, b, m, n
        _require(seen == min(index["pair_count"], (i + 1) * PAGE), "Invalid identity page size")
    _require(seen == index["pair_count"], "Identity pair count mismatch")


def _expand(table, a, b, m, n):
    ha, _, ga, sa, ra, ca = table[a]
    hb, _, gb, sb, rb, cb = table[b]
    status = "verified" if ca == cb == "verified" else "incomplete_panel"
    return (a, b, ga, gb, sa, sb, ra, rb, str(m), str(n), _pct(m, n), ha, hb, status)


def iter_rows(repo, genus, index):
    folder = _folder(repo, genus)
    _validate_index(index, genus)
    def read(name):
        return _safe(folder / name).read_bytes()
    table = _read_records(read("records.tsv"), index)
    for row in _pairs(index, table, read):
        yield _expand(table, *row)


def catalogue(genus, files, *, sequences=None):
    """Bind both roles to the eligible, current sequence, not just the accession."""
    state = json.loads(files["state.json"])
    _require(state["genus"] == genus, "Wrong candidate genus")
    for file, field in (("members.json", "members_sha256"), ("all_sequences.fasta", "all_sequences_sha256"),
                        ("representatives.fasta", "representatives_sha256")):
        _require(_hash(files[file]) == state[field], "Candidate changed during identity export")
    members = json.loads(files["members.json"])
    reps = {accession(h): seq for h, seq in records(files["representatives.fasta"].decode("ascii"))}
    table = {}
    for h, seq in records(files["all_sequences.fasta"].decode("ascii")):
        key, tags = accession(h), fields(h)
        row = members.get(key, {})
        sha = _hash(seq.encode("ascii"))
        if (row.get("status") != "eligible" or sha != row.get("sequence_sha256")
                or (key in reps and (seq != reps[key] or row.get("representative") != key))
                or row.get("pending_representative")):
            continue
        try:
            align.coding_translation(seq)
        except ValueError:
            continue
        _require(tags["GENUS"] == genus and key not in table, "Invalid identity catalogue record")
        role = "representative" if key in reps else "member"
        status = "incomplete_panel" if row.get("link_review") else "verified"
        table[key] = (sha, len(seq), tags["GROUP"], tags["SPECIES"], role, status)
        if sequences is not None:
            sequences[key] = seq
    return table


def _write_index(path, genus, state_bytes, table, pair_rows):
    path.mkdir()
    write_tsv(path / "records.tsv", RECORDS, ((k, *table[k]) for k in sorted(table)))
    index = dict(schema=SCHEMA, genus=genus, state_sha256=_hash(state_bytes),
                 target_version=json.loads(state_bytes)["target_version"], method=align.METHOD,
                 method_sha256=method_hash(align.METHOD), records_sha256=digest(path / "records.tsv"),
                 record_count=len(table), pages={}, pair_count=0)
    while True:
        rows = list(islice(pair_rows, PAGE))
        if not rows:
            break
        name = _page(len(index["pages"]))
        write_tsv(path / name, PAIR, ((a, b, m, n, _pct(m, n)) for a, b, m, n in rows))
        index["pages"][name] = digest(path / name)
        index["pair_count"] += len(rows)
    _validate_index(index, genus)
    (path / "index.json").write_text(json.dumps(index, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return index


class PairArchive:
    """Stream previous measurements into a private, disposable sorted index."""

    def __init__(self, repo, genus):
        self.root = Path(repo).resolve()
        self.genus = genus
        from .nt_store import GroupStore
        self.folder = _folder(self.root, genus)
        self.seed = GroupStore(self.root, genus)
        self.old = {}
        self.reused = 0
        self.published = None
        self.stack = ExitStack()

    def __enter__(self):
        try:
            self.db = sqlite3.connect("")  # private on-disk temporary database
            self.stack.callback(self.db.close)
            self.db.execute("CREATE TABLE pairs(a TEXT, b TEXT, m INT, n INT, fresh INT,"
                            " PRIMARY KEY(a,b)) WITHOUT ROWID")
            self.baseline = None
            if self.folder.exists():
                index = read_index(self.root, self.genus)
                self.baseline = digest(self.folder / "index.json")
                def read(name):
                    return _safe(self.folder / name).read_bytes()
                rows = _read_records(read("records.tsv"), index)
                if index["method"] == align.METHOD:
                    self.old = rows
                    self.db.executemany("INSERT INTO pairs VALUES(?,?,?,?,0)", _pairs(index, rows, read))
                    self.db.commit()
                else:
                    print("Identity method changed. Ignoring previous measurements for " + self.genus, flush=True)
            return self
        except BaseException:
            self.stack.close()
            raise

    def __exit__(self, *exc):
        self.stack.close()

    def compare(self, matrix, a, b, hashes, seq_a, seq_b):
        """An unchanged pair can also be reused if the roles have been reversed."""
        from fractions import Fraction
        lo, hi = sorted((a, b))
        if (lo in self.old and hi in self.old and self.old[lo][0] == hashes[lo]
                and self.old[hi][0] == hashes[hi]):
            previous = self.db.execute("SELECT m,n FROM pairs WHERE a=? AND b=?", (lo, hi)).fetchone()
            if previous is not None:
                self.reused += 1
                m, n = previous
                return Fraction(100 * m, n)
        block = self.seed.lookup(a, b, hashes[a], hashes[b])
        if block is not None:
            m, n = block
            self.reused += 1
            self.add(lo, hi, m, n)
            return Fraction(100 * m, n)
        score, m, n = matrix.compare(seq_a, seq_b)
        self.add(lo, hi, m, n)
        return score

    def add(self, a, b, m, n):
        _require(a < b, "Expected an unordered pair of distinct accessions")
        self.db.execute("INSERT OR REPLACE INTO pairs VALUES(?,?,?,?,1)", (a, b, m, n))

    def project(self, table):
        """Remove stale endpoints. Relabelling a valid sequence preserves its score."""
        self.db.execute("CREATE TEMP TABLE current(id TEXT PRIMARY KEY, same INT, bucket TEXT) WITHOUT ROWID")
        self.db.executemany("INSERT INTO current VALUES(?,?,?)",
                            ((key, int(key in self.old and row[0] == self.old[key][0]), _bucket(self.genus, row[2]))
                             for key, row in table.items()))
        self.db.execute("DELETE FROM pairs WHERE a NOT IN (SELECT id FROM current) "
                        "OR b NOT IN (SELECT id FROM current) OR (fresh=0 AND ("
                        "a IN (SELECT id FROM current WHERE same=0) OR b IN (SELECT id FROM current WHERE same=0)))")
        # An accession moved to another group keeps its scores only within that group.
        if any(k in self.old and v[2] != self.old[k][2] for k, v in table.items()):
            self.db.execute("DELETE FROM pairs WHERE (SELECT bucket FROM current WHERE id=a) "
                            "!= (SELECT bucket FROM current WHERE id=b)")
        self.db.commit()

    _selected = (" FROM pairs JOIN selected AS x ON x.id = pairs.a "
                 "JOIN selected AS y ON y.id = pairs.b AND x.bucket = y.bucket")

    def select(self, groups):
        self.db.execute("CREATE TEMP TABLE selected(id TEXT PRIMARY KEY, bucket TEXT) WITHOUT ROWID")
        self.db.executemany("INSERT INTO selected VALUES(?,?)", ((k, group) for group, keys in
                                                                 groups.items() for k in keys))
        return self.db.execute("SELECT count(*)" + self._selected).fetchone()[0]

    def missing(self, keys):
        for i, a in enumerate(keys):
            present = {row[0] for row in self.db.execute("SELECT b FROM pairs WHERE a=?", (a,))}
            for j in range(i + 1, len(keys)):
                b = keys[j]
                if b not in present:
                    yield a, b

    def export(self, output, table, state_bytes, *, selected=False):
        """Prepare before installing. Bound each standalone HTML viewer's memory."""
        self.db.commit()
        self.folder.parent.mkdir(parents=True, exist_ok=True)
        self.work = Path(self.stack.enter_context(TemporaryDirectory(prefix=".pair-", dir=self.folder.parent)))
        self.published = self.work / "data"
        query = "SELECT a,b,m,n FROM pairs"
        index = _write_index(self.published, self.genus, state_bytes, table,
                             self.db.execute(query + " ORDER BY a,b"))
        if selected:
            query = "SELECT a,b,m,n" + self._selected
        cursor = self.db.execute(query + " ORDER BY a,b")
        total, part = 0, 0
        while True:
            first = cursor.fetchone()
            if first is None and part:
                break
            part += 1
            suffix = f"-{part:03d}" if part > 1 else ""
            tsv = output / ("pairs" + suffix + ".tsv")
            with tsv.open("x", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                writer.writerow(COLUMNS)
                if first:
                    writer.writerow(_expand(table, *first))
                    total += 1
                    for row in islice(cursor, REPORT - 1):
                        writer.writerow(_expand(table, *row))
                        total += 1
            write_view(output / ("index" + suffix + ".html"), tsv, genus=self.genus,
                       version=index["target_version"], method=index["method"],
                       state_sha256=index["state_sha256"])
        return dict(pair_count=index["pair_count"], report_pairs=total, report_parts=part,
                    eligible_records=len(table), state_sha256=index["state_sha256"],
                    method_sha256=index["method_sha256"], target_version=index["target_version"])

    def install(self):
        """The Actions writer commits this directory together with its candidate."""
        folder = _folder(self.root, self.genus)
        if self.baseline is not None:
            read_index(self.root, self.genus)
            _require(self.baseline == digest(_safe(folder / "index.json")), "Identity baseline changed")
            if self.baseline == digest(self.published / "index.json"):
                return
        else:
            _require(not folder.exists(), "Identity baseline changed")
        old = self.work / "old"
        if folder.exists():
            folder.rename(old)
        try:
            self.published.rename(folder)
        except BaseException:
            if old.exists():
                old.rename(folder)
            raise


def verify_delta(repo, base, names, payload):
    """Validate a complete virtual snapshot from a base commit and sparse writes."""
    from .candidate_actions import git
    changed = set(names)
    prefixes = set()
    for name in changed:
        if name.startswith("identities/"):
            parts = name.split("/")
            _require(len(parts) == 3 and parts[1] in GENERA.values() and _known(parts[2]),
                     "Unexpected identity path")
            prefixes.add(parts[1])

    def content(name):
        if name in changed:
            return _safe(payload / name).read_bytes()
        entry = git(repo, "ls-tree", base, "--", name)
        _require(entry.startswith(b"100644 blob "), "Missing or unsafe baseline file " + name)
        return git(repo, "show", base + ":" + name)

    for genus in sorted(prefixes):
        folder = f"identities/{genus}/"
        _require(folder + "index.json" in changed, "Missing updated identity index")
        def read(key):
            return content(folder + key)
        index = _validate_index(json.loads(read("index.json")), genus)
        _require(index["method"] == align.METHOD, "Mismatched identity method")
        if any(not name.startswith("identities/") for name in names):
            _require(version(index["target_version"])[:2] >= (2026, 2), "Unexpected update version")
        old_files = set(git(repo, "ls-tree", "-r", "--name-only", base, "--", folder).decode().splitlines())
        target = {folder + x for x in (*FIXED, *index["pages"])}
        for name in changed:
            if name.startswith(folder):
                _require(name in target or (name in old_files and PAGE_FILE.fullmatch(Path(name).name)
                         and not os.path.lexists(payload / name)), "Unexpected identity page or deletion")
        _require(old_files - target <= changed, "Missing identity page deletion")
        files = {file: content(f"candidates/{genus}/" + file) for file in
                 ("state.json", "members.json", "all_sequences.fasta", "representatives.fasta")}
        state = json.loads(files["state.json"])
        _require(index["state_sha256"] == _hash(files["state.json"])
                 and index["target_version"] == state["target_version"], "Identity snapshot is stale")
        table = _read_records(read("records.tsv"), index)
        _require(table == catalogue(genus, files), "Identity records do not match candidate sequences")
        current = _pairs(index, table, read)
        if folder + "index.json" in old_files:
            def before(key):
                return git(repo, "show", base + ":" + folder + key)
            old = _validate_index(json.loads(before("index.json")), genus)
            if old["method"] == index["method"]:
                prior = _read_records(before("records.tsv"), old)
                keep = {k: _bucket(genus, v[2]) for k, v in table.items()
                        if k in prior and v[0] == prior[k][0]}
                # Sorted streaming merge. A batch must never lose or overwrite
                # an unchanged measurement, even when page boundaries move.
                for a, b, m, n in _pairs(old, prior, before):
                    if a in keep and b in keep and keep[a] == keep[b]:
                        row = next(current, None)
                        while row and row[:2] < (a, b):
                            row = next(current, None)
                        _require(row == (a, b, m, n), "Lost or changed a valid identity measurement")
        for _ in current:
            pass
