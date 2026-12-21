"""Shared SCANellome numbering for proposed species in candidate trees."""
import re

from .config import GENERA

# The existing Beta 8xx and 9xx series belong to J and K, respectively.
BETA_SERIES = dict(A=100, B=200, C=300, D=400, E=500, F=600, G=700, J=800, K=900, NA=0, H=0)


UNCLASSIFIED_CODES = {GENERA["alpha"]: "TTV", GENERA["beta"]: "TTMV", GENERA["gamma"]: "TTMDV"}


# Published suffixes remain reserved after a move, merger or change of name.
# SCANellome V2, doi:10.3390/v16091349, Table S1 (including chimpanzee 006B).
# 2025.2 adds TTMDV 012C and 003D. 2025.3 adds TTMV 047K.
# The unsuffixed Unclassified-TTMV-001 has no group counter.
PROVISIONAL_FLOORS = {
    "TTMV": dict(A=12, B=6, C=6, D=16, E=4, F=17, G=34, J=1, K=47),
    "TTMDV": dict(A=8, B=27, C=12, D=3, E=2),
}

# These 2025.2/2025.3 mergers have disappeared from the current folders.
# A future restoration must be a reviewed migration, never a fresh no-hit.
MERGED_EPITHETS = {
    GENERA["beta"]: ("homini416",),
    GENERA["gamma"]: ("homidi34", "homidi50"),
}


# Reviewed historical names from SCANellome V2, Table S1. Each move also
# requires a matching accession and ORF1 digest in the candidate ledger.
RESTORED_NAMES = {
    (GENERA["gamma"], "B", "Gammatorquevirus_homidi30", "Unclassified-TTMDV-027B"): "Gammatorquevirus_homidi50",
}


def next_provisional(genus, group, labels):
    """Allocate independently from the binomial series, with no gap reuse."""
    code = UNCLASSIFIED_CODES.get(genus)
    if not code or not re.fullmatch(r"[A-Z]", group):
        return None
    highest = PROVISIONAL_FLOORS.get(code, {}).get(group, 0)
    pattern = re.compile(rf"Unclassified-{code}-([0-9]{{3}}){group}", re.I)
    for name in labels:
        if isinstance(name, str) and (match := pattern.fullmatch(name.strip())):
            highest = max(highest, int(match[1]))
    return None if highest == 999 else f"Unclassified-{code}-{highest + 1:03d}{group}"


def provisional_label(genus, group, label):
    """A curator may explicitly reserve a group-local placeholder for a no-hit ORF1."""
    code = UNCLASSIFIED_CODES.get(genus)
    return bool(code and re.fullmatch(r"[A-Z]", group)
                and re.fullmatch(rf"Unclassified-{code}-(?!000)[0-9]{{3}}{group}", label))


def named_species(data):
    """Read just SPECIES fields, including archived FASTA annotations."""
    for line in data.splitlines():
        if line.startswith(b">"):
            for field in line.split(b","):
                if field.startswith(b"SPECIES="):
                    yield field[8:].decode("utf-8").strip()


def reserved_names(genus, labels):
    """Accept folder and header forms, reserving both names of a merged taxon."""
    names = {genus + "-" + epithet for epithet in MERGED_EPITHETS.get(genus, ())}
    for label in labels:
        if not isinstance(label, str):
            continue
        normal = label.strip().casefold().replace("_", "-", 1)
        if not normal.startswith(genus.casefold() + "-"):
            continue
        suffix = normal[len(genus) + 1:]
        names.add(genus + "-" + suffix)
        composite = re.fullmatch(r"([a-z]+)([0-9]+(?:[%&/][0-9]+)+)", suffix)
        if composite:
            names.update(genus + "-" + composite[1] + n for n in re.split(r"[%&/]", composite[2]))
    return names


def proposals(genus, groups, labels):
    """Append to a series. Gaps and numbers associated with a merger stay reserved."""
    used = {}
    for label in reserved_names(genus, labels):
        part = re.fullmatch(r"([a-z]+)([0-9]{1,12})", label[len(genus) + 1:])
        if part:
            used.setdefault(part[1], set()).add(int(part[2]))

    def next_name(prefix, base=0, end=None):
        last = max((n for n in used.get(prefix, ()) if n > base and (end is None or n < end)), default=base)
        if end is not None and last + 1 >= end:
            return []
        return [f"{genus}-{prefix}{last + 1}"]

    result = {}
    for group in groups:
        names = []
        if genus == GENERA["beta"] and group in BETA_SERIES:
            base = BETA_SERIES[group]
            names = next_name("homini", base, base + 100)
        elif genus == GENERA["gamma"]:
            names = next_name("homidi")
        elif genus == GENERA["alpha"]:
            names = next_name("homin")
            if group == "NA" and used.get("cerco"):
                names += next_name("cerco")
        result[group] = names
    return result


def committed_names(genus, ref, git):
    """Use the same frozen Git inputs for displaying and validating the proposal."""
    listing = git("ls-tree", "-rz", "--name-only", ref, "--", "src", "FASTA").decode().split("\0")
    names = set()
    for path in listing:
        if path.startswith("src/db_" + genus + "-") and path.count("/") == 3:
            names.add(path.split("/")[2])
        elif path.startswith("FASTA/" + genus + "_") and path.endswith(".fasta") and path.count("/") == 1:
            names.update(named_species(git("show", ref + ":" + path)))
    return names


def verify_number(genus, group, species, labels):
    if provisional_label(genus, group, species):
        if species != next_provisional(genus, group, labels):
            raise ValueError("Unclassified identifier is reserved or out of sequence")
        return
    if species not in proposals(genus, [group], labels)[group]:
        raise ValueError("Species number is no longer available or does not match this group. Reload the current tree.")
