"""Legacy names, groups and supported primate genera."""

from contextlib import contextmanager
from pathlib import Path
import fcntl
import hashlib
import json
import os

GENERA = {
    "alpha": "Alphatorquevirus",
    "beta": "Betatorquevirus",
    "gamma": "Gammatorquevirus",
    "he": "Hetorquevirus",
    "sade": "Sadetorquevirus",
    "yod": "Yodtorquevirus",
    "lamed": "Lamedtorquevirus",
    "mem": "Memtorquevirus",
    "samek": "Samektorquevirus",
    "omega": "Omegatorquevirus",
    "epsilon": "Epsilontorquevirus",
    "zeta": "Zetatorquevirus",
}
SMALL = [GENERA[x] for x in ("he", "sade", "yod", "lamed", "mem", "samek")]
PRERELEASE_GENERA = (GENERA["alpha"], GENERA["beta"], GENERA["gamma"], *SMALL)
GROUPS = {GENERA[x]: x.capitalize() for x in ("alpha", "beta", "gamma")}
UNCLASSIFIED = "Unclassified"
APPLICATION_MARKER = ".update2026-application.json"
REFERENCE_DECISIONS = Path("config/reference_decisions.tsv")


def reference_decisions_path(root):
    """Return the optional versioned policy shared by processing and metadata checks."""
    path = Path(root) / REFERENCE_DECISIONS
    if not os.path.lexists(path):
        return None
    if path.is_symlink() or path.parent.is_symlink():
        raise ValueError(f"Unexpected symlink in reference decisions path - {path}")
    if not path.is_file():
        raise ValueError(f"Expected a regular reference decisions file - {path}")
    return path


def select_genera(names, *, include_unclassified=True):
    aliases = dict(GENERA)
    aliases.update({g.lower(): g for g in GENERA.values()})
    aliases.update(
        {"ttv": GENERA["alpha"], "ttmv": GENERA["beta"], "ttmdv": GENERA["gamma"]}
    )
    aliases.update(
        {
            "a": GENERA["alpha"],
            "b": GENERA["beta"],
            "g": GENERA["gamma"],
            "unclassified": UNCLASSIFIED,
            "unclasified": UNCLASSIFIED,
        }
    )
    selected = []
    for name in names:
        name = name.lower()
        if name == "small":
            values = SMALL
        elif name in {"all", "primates"}:
            values = [*GENERA.values(), UNCLASSIFIED]
        elif name in aliases:
            values = [aliases[name]]
        else:
            raise ValueError(
                "Unknown genus - "
                + name
                + ". Choose from "
                + ", ".join(GENERA)
                + ", small, primates, unclassified"
            )
        selected.extend(g for g in values if g not in selected)
    return (
        selected if include_unclassified else [g for g in selected if g != UNCLASSIFIED]
    )


def genus_directories(src, genus):
    roots = sorted(p for p in src.glob("db_" + genus + "-*") if p.is_dir())
    plain = src / ("db_" + genus)
    if plain.is_dir():
        if roots:
            raise ValueError(
                "Conflicting directories for "
                + genus
                + ". Combine db_"
                + genus
                + " and its variants before continuing"
            )
        roots = [plain]
    if not roots:
        raise ValueError("Missing directory db_" + genus + " in " + str(src))
    if any(p.is_symlink() for p in roots):
        raise ValueError("Database directories cannot be symlinks")
    return roots


@contextmanager
def locked(src, shared=False, resume=None):
    descriptor = os.open(src, os.O_RDONLY)
    try:
        try:
            fcntl.flock(
                descriptor, (fcntl.LOCK_SH if shared else fcntl.LOCK_EX) | fcntl.LOCK_NB
            )
        except BlockingIOError:
            raise RuntimeError("Another update is using this src directory") from None
        merge_marker = src / ".scanellome-merge.json"
        if merge_marker.exists():
            raise RuntimeError(
                "Merge interrupted. Check the backup listed in " + str(merge_marker)
            )
        marker = src / APPLICATION_MARKER
        if marker.exists():
            pending = Path(json.loads(marker.read_text())["output"]).resolve()
            if resume is None or Path(resume).resolve() != pending:
                raise RuntimeError(
                    "Update interrupted. Resume with the software version that prepared this directory - "
                    + str(pending)
                )
        yield
    finally:
        os.close(descriptor)


def save_json(path, data):
    temporary = path.with_name(path.name + ".tmp")
    try:
        with temporary.open("w") as stream:
            stream.write(json.dumps(data, ensure_ascii=False, indent=2) + "\n")
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
        sync_directory(path.parent)
    finally:
        temporary.unlink(missing_ok=True)


def sync_directory(path):
    descriptor = os.open(path, os.O_RDONLY)
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def source_fingerprint(src, ignore=(), acc_bytes=None):
    """Detect reference changes during processing or before an update is applied."""
    from .registry import history_path

    history = history_path(src)
    paths = list(src.glob("db_*/*/*.fasta"))
    if history.name == "acc.csv":
        paths += list((src / "AC_list").glob("*.txt"))
    paths += [
        history,
        src / "lookUpTable/ICTV.csv",
        src / "ORF1.sh",
        src / "codon_terminaison_check.sh",
    ]
    h = hashlib.sha256()
    ignored = set(ignore)
    directories = [p for p in src.glob("db_*") if p.is_dir() or p.is_symlink()]
    directories += [p for p in src.glob("db_*/*") if p.is_dir() or p.is_symlink()]
    directories += [p for p in (src / "lookUpTable", src / "AC_list") if p.exists()]
    for path in sorted(set(directories)):
        if path.is_symlink():
            raise ValueError("Directory symlinks are unsupported - " + str(path))
        h.update(b"DIR\0" + str(path.relative_to(src)).encode() + b"\0")
    for path in sorted(paths):
        relative = str(path.relative_to(src))
        if path.is_symlink():
            raise ValueError("File symlinks are unsupported - " + str(path))
        if relative in ignored:
            continue
        data = (
            acc_bytes
            if path == history and acc_bytes is not None
            else path.read_bytes()
        )
        h.update(b"FILE\0" + relative.encode() + b"\0")
        h.update(hashlib.sha256(data).digest())
    # Keep the exact legacy digest for repositories without this optional file.
    decisions = reference_decisions_path(src.parent)
    if decisions is not None:
        h.update(b"POLICY\0" + REFERENCE_DECISIONS.as_posix().encode() + b"\0")
        h.update(hashlib.sha256(decisions.read_bytes()).digest())
    return h.hexdigest()
