"""Noms historiques, groupes et périmètre des genres primates de la base."""
from contextlib import contextmanager
import fcntl
import hashlib
import json
import os

GENERA = {
    "alpha": "Alphatorquevirus", "beta": "Betatorquevirus",
    "gamma": "Gammatorquevirus", "he": "Hetorquevirus",
    "sade": "Sadetorquevirus", "yod": "Yodtorquevirus",
    "lamed": "Lamedtorquevirus", "mem": "Memtorquevirus",
    "samek": "Samektorquevirus", "omega": "Omegatorquevirus",
    "epsilon": "Epsilontorquevirus", "zeta": "Zetatorquevirus",
}
SMALL = [GENERA[x] for x in ("he", "sade", "yod", "lamed", "mem", "samek")]
GROUPS = {GENERA[x]: x.capitalize() for x in ("alpha", "beta", "gamma")}
UNCLASSIFIED = "Unclassified"
APPLICATION_MARKER = ".update2026-application.json"


def genus_directories(src, genus):
    roots = sorted(p for p in src.glob("db_" + genus + "-*") if p.is_dir())
    plain = src / ("db_" + genus)
    if plain.is_dir():
        if roots:
            raise ValueError("Multiple database layouts for " + genus)
        roots = [plain]
    if not roots:
        raise ValueError("Missing db_" + genus + " in " + str(src))
    if any(p.is_symlink() for p in roots):
        raise ValueError("Symlinked database directory")
    return roots


@contextmanager
def locked(src, shared=False):
    descriptor = os.open(src, os.O_RDONLY)
    try:
        try:
            fcntl.flock(descriptor, (fcntl.LOCK_SH if shared else fcntl.LOCK_EX) | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError("Source directory locked") from None
        marker = src / APPLICATION_MARKER
        if marker.exists():
            raise RuntimeError("Unfinished database update")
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
    """Détecte aussi une modification des références pendant un calcul ou avant apply."""
    paths = list(src.glob("db_*/*/*.fasta")) + list((src / "AC_list").glob("*.txt"))
    paths += [src / "acc.csv", src / "lookUpTable/ICTV.csv",
              src / "ORF1.sh", src / "codon_terminaison_check.sh"]
    h = hashlib.sha256()
    ignored = set(ignore)
    directories = [p for p in src.glob("db_*") if p.is_dir() or p.is_symlink()]
    directories += [p for p in src.glob("db_*/*") if p.is_dir() or p.is_symlink()]
    directories += [p for p in (src / "lookUpTable", src / "AC_list") if p.exists()]
    for path in sorted(set(directories)):
        if path.is_symlink():
            raise ValueError("Symlinked directory - " + str(path))
        h.update(b"DIR\0" + str(path.relative_to(src)).encode() + b"\0")
    for path in sorted(paths):
        relative = str(path.relative_to(src))
        if path.is_symlink():
            raise ValueError("Symlinked file - " + str(path))
        if relative in ignored:
            continue
        data = acc_bytes if path == src / "acc.csv" and acc_bytes is not None else path.read_bytes()
        h.update(b"FILE\0" + relative.encode() + b"\0")
        h.update(hashlib.sha256(data).digest())
    return h.hexdigest()
