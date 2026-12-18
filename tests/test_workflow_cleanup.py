from scanellome_db import trial
from scanellome_db.config import PRERELEASE_GENERA
from scanellome_db.metadata import previous


def test_trial_versions_follow_each_genus(repo, tmp_path, monkeypatch):
    first, second = PRERELEASE_GENERA[:2]
    original = previous(repo, first)
    year = original.stem.split("_")[1].split(".")[0]
    for genus, minor in ((first, 9), (first, 10), (second, 8)):
        path = repo.fasta / f"{genus}_{year}.{minor}.fasta"
        path.write_bytes(previous(repo, genus).read_bytes())

    calls = {}

    def preview(repo, genus, dest, *, release, previous_fasta, accessions, preview):
        assert preview
        calls[genus] = (previous_fasta.stem, release)
        dest.mkdir(parents=True)
        (dest / "representatives.preview.fasta").write_bytes(previous_fasta.read_bytes())
        return {"genus": genus}

    monkeypatch.setattr(trial, "build_representatives", preview)
    trial.run_trial(repo, tmp_path / "latest", None, None, 2)
    assert set(calls) == set(PRERELEASE_GENERA)
    assert calls[first] == (f"{first}_{year}.10", f"{year}.11")
    assert calls[second] == (f"{second}_{year}.8", f"{year}.9")
    trial.run_trial(repo, tmp_path / "selected", None, f"{year}.10", 2)
    assert calls[first] == (f"{first}_{year}.9", f"{year}.10")
