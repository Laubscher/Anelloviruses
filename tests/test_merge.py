from unittest.mock import patch
import pytest
from scanellome_db.config import GENERA, source_fingerprint
from scanellome_db.core import write_fasta
from scanellome_db.merge import merge_species


def candidate(repo):
    genus = GENERA["he"]
    source = genus + "-candidate1"
    target = genus + "-hominid1"
    folder = repo.src / ("db_" + genus + "-NA") / source
    folder.mkdir()
    write_fasta(folder / "NZ123456.fasta", [("NZ123456", "ATG" + "CCC" * 598 + "TAA")])
    with (repo.src / "lookUpTable/ICTV.csv").open("a") as fp:
        fp.write(source + ",False\n")
    return genus, source, target


def test_merge_is_preview_until_explicit_apply(repo, tmp_path):
    genus, source, target = candidate(repo)
    before = source_fingerprint(repo.src)
    assert not merge_species(repo, genus, [source], target)["applied"]
    assert source_fingerprint(repo.src) == before
    result = merge_species(
        repo, genus, [source], target, output=tmp_path / "merge", apply=True
    )
    assert result["applied"]
    assert (repo.src / ("db_" + genus + "-NA") / target / "NZ123456.fasta").is_file()
    assert not (repo.src / ("db_" + genus + "-NA") / source).exists()
    assert source not in (repo.src / "lookUpTable/ICTV.csv").read_text()


def test_official_species_cannot_be_absorbed(repo):
    genus, source, target = candidate(repo)
    with pytest.raises(ValueError, match="False"):
        merge_species(repo, genus, [target], source)


def test_failed_merge_rolls_back_copied_files(repo, tmp_path):
    import scanellome_db.merge as module

    genus, source, target = candidate(repo)
    before = source_fingerprint(repo.src)
    original = module.publish_file

    def fail(*args):
        original(*args)
        raise OSError("simulated failure after copy")

    with patch.object(module, "publish_file", fail), pytest.raises(OSError):
        merge_species(
            repo, genus, [source], target, output=tmp_path / "merge", apply=True
        )
    assert source_fingerprint(repo.src) == before
    assert not (repo.src / ".scanellome-merge.json").exists()
