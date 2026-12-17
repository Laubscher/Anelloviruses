from pathlib import Path
import shutil
import pytest
from scanellome_db.config import GENERA, GROUPS
from scanellome_db.core import write_fasta
from scanellome_db.metadata import FIELDS, group_name, species_name
from scanellome_db.repository import Repository


@pytest.fixture
def repo(tmp_path):
    root = tmp_path / "repo with spaces"
    src = root / "src"
    (src / "AC_list").mkdir(parents=True)
    (src / "lookUpTable").mkdir()
    (root / "FASTA").mkdir()
    (root / "config").mkdir()
    (root / "config/curation.tsv").write_text("accession\tstatus\treason\n")
    source = Path(__file__).resolve().parents[1] / "src"
    for name in ("ORF1.sh", "codon_terminaison_check.sh"):
        shutil.copyfile(source / name, src / name)
    (src / "lookUpTable/HOST.csv").write_text("Hs,Homo_sapiens\nPt,Pan_troglodytes\n")
    ictv, ids = [], []
    for i, genus in enumerate(GENERA.values()):
        group = "A" if genus in GROUPS else "NA"
        species = genus + "-hominid1"
        database = "db_" + genus + "-" + group
        folder = src / database / species
        folder.mkdir(parents=True)
        acc = f"AC{i:06d}"
        seq = "ATG" + "CAA" * 598 + "TAA"
        write_fasta(folder / (acc + ".fasta"), [(acc, seq)])
        if genus in GROUPS:
            path = src / ("db_Group-" + GROUPS[genus]) / (GROUPS[genus] + "-A")
            path.mkdir(parents=True)
            write_fasta(path / (acc + ".fasta"), [(acc, seq)])
        values = (
            genus,
            group_name(genus, database),
            species_name(genus, species),
            "n/a",
            "Homo_sapiens",
            "True",
        )
        header = acc + "".join(f",{k}={v}" for k, v in zip(FIELDS, values))
        write_fasta(root / "FASTA" / (genus + "_2025.3.fasta"), [(header, seq)])
        ictv.append(species + ",True\n")
        ids.append(acc)
    (src / "lookUpTable/ICTV.csv").write_text("".join(ictv))
    (src / "acc.csv").write_text("\n".join(ids) + "\n")
    return Repository(root)
