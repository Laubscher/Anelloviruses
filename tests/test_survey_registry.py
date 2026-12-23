import json
from hashlib import sha256
import shutil

import pytest

from scanellome_db.acquisition import collect
from scanellome_db.screening import survey_registry as registry
from test_external_fasta import CDS, annotated
from test_family_collection_2026_2 import BETA, Client, record


def survey(repo, path, rows):
    client = Client(rows)
    collect(repo, ["unclassified"], path, client=client, family_survey=True)
    # The retained ledger must never suppress a later acquisition.
    assert set(rows) == set(client.fetched)
    return path


def test_merge_versions_unchanged_replays_and_later_observations(repo, tmp_path, monkeypatch):
    first = survey(repo, tmp_path / "first", {
        "AA111111.1": record("AA111111.1", "pig"),
        "AA111112.1": annotated("AA111112.1", "Wawtorquevirus"),
        "AA111113.1": record("AA111113.1", "human"),
        "AA111114.1": record("AA111114.1", None, genus=BETA),
    })
    path = repo.root / registry.PATH
    assert registry.persist(repo.root, first) == 2
    before = path.read_bytes()
    assert b"Sus_scrofa" not in before and CDS.encode() not in before
    parsed = registry.validate(before)
    assert parsed["AA111112.1"][-1] == sha256(CDS.encode()).hexdigest()
    assert parsed["AA111111.1"][-5] == "unresolved_taxonomy"
    with monkeypatch.context() as ctx:
        ctx.setattr(registry, "atomic_bytes", lambda *args: pytest.fail("unchanged data rewritten"))
        assert registry.persist(repo.root, first) == 2
    second = survey(repo, tmp_path / "second",
                    {"AA111111.1": record("AA111111.1", "pig", genus="Gyrovirus")})
    assert registry.persist(repo.root, second) == 2
    changed = registry.validate(path.read_bytes())
    assert changed["AA111111.1"][-5:] == ("external_taxonomy", "held", "no_explicit_cds", "0", "")
    third = survey(repo, tmp_path / "third", {"AA111111.2": record("AA111111.2")})
    assert registry.persist(repo.root, third) == 3
    latest = registry.validate(path.read_bytes())
    assert list(latest) == ["AA111111.1", "AA111111.2", "AA111112.1"]
    assert latest["AA111112.1"] == parsed["AA111112.1"]


def test_older_snapshot_without_manifest_and_empty_survey(repo, tmp_path):
    path = repo.root / registry.PATH
    empty = survey(repo, tmp_path / "empty", {})
    assert registry.persist(repo.root, empty) == 0 and not path.exists()
    old = survey(repo, tmp_path / "old", {"BB112233.1": record("BB112233.1", "pig", genus="Gyrovirus")})
    info = json.loads((old / "snapshot.json").read_bytes())
    del info["external_genera"]
    (old / "snapshot.json").write_text(json.dumps(info))
    shutil.rmtree(old / "external_genera")
    assert registry.persist(repo.root, old) == 1
    assert registry.validate(path.read_bytes())["BB112233.1"][-4:] == ("unavailable", "", "0", "")


def test_reject_noncanonical_or_untrusted_data(repo, tmp_path):
    folder = survey(repo, tmp_path / "survey", {
        "CC111111.1": annotated("CC111111.1", "Etatorquevirus"),
        "CC111112.1": record("CC111112.1", "pig"),
    })
    registry.persist(repo.root, folder)
    data = (repo.root / registry.PATH).read_bytes()
    header, one, two = data.splitlines(keepends=True)
    checksum = sha256(CDS.encode()).hexdigest().encode()
    for invalid in (data[:-1], one + two, header + two + one, data + two,
                    data.replace(b"CC111112.1", b"=A()"), data.replace(b".1\t", b"\t"),
                    data.replace(b"non_primate", b"exact_host"), data.replace(b"1500", b"1499"),
                    data.replace(checksum, b""), data.replace(b"\n", b"\r\n"),
                    data.replace(b"Etatorquevirus", b"../../path"), data.replace(b"held", b"other") + b"\n"):
        with pytest.raises(ValueError):
            registry.validate(invalid)


@pytest.mark.parametrize("fault", ["survey", "manifest", "ledger", "link"])
def test_failure_preserves_ledger(repo, tmp_path, fault):
    folder = survey(repo, tmp_path / "input", {"BB112233.1": record("BB112233.1", "pig", genus="Gyrovirus")})
    registry.persist(repo.root, folder)
    path = repo.root / registry.PATH
    if fault == "survey":
        (folder / "family_survey.tsv").write_text("changed")
    elif fault == "manifest":
        (folder / "external_genera/manifest.tsv").write_text("changed")
    elif fault == "link":
        path.rename(tmp_path / "other")
        path.symlink_to(tmp_path / "other")
    else:
        path.write_bytes(b"unrecognized\n")
    before = path.read_bytes()
    with pytest.raises(ValueError):
        registry.persist(repo.root, folder)
    assert before == path.read_bytes()


def test_current_mirror_numeric_versions_and_manual_ownership(repo, tmp_path):
    def apply(name, rows, owned=()):
        registry.persist(repo.root, survey(repo, tmp_path / name, rows), owned=owned)
        return registry.validate((repo.root / registry.PATH).read_bytes())

    first = "AA100001.2"
    newer = "AA100001.10"
    held = "AA100001.11"
    other = "AA100002.1"
    out = repo.root / registry.DIRECTORY
    a, b = out / "Wawtorquevirus.fasta", out / "Gyrovirus.fasta"
    apply("first", {first: annotated(first, "Wawtorquevirus"),
                    other: annotated(other, "Wawtorquevirus")})
    assert a.read_text().count(">") == 2
    for name, source in [("next", {newer: annotated(newer, "Gyrovirus", feature="VP1")}),
                         ("stale", {first: annotated(first, "Wawtorquevirus")})]:
        rows = apply(name, source)
        assert rows[newer].previous_version == first and rows[first].mirror_status == "superseded"
        assert rows[newer].mirror_status == "current"
        assert first not in a.read_text() and other in a.read_text() and newer in b.read_text()
    rows = apply("partial", {held: annotated(held, "Gyrovirus", feature="VP1", partial=True)}, owned=[other])
    assert rows[held].mirror_status == "held" and not b.exists()
    assert rows[other].mirror_status == "manual" and not a.exists()
    assert rows[newer].sha256 and rows[newer].mirror_status == "superseded"


def test_sparse_ci_mirror_validation(repo, tmp_path, monkeypatch):
    from scanellome_db import candidate_actions as actions

    key = "AA100001.1"
    first = survey(repo, tmp_path / "first", {key: annotated(key, "Etatorquevirus")})
    registry.persist(repo.root, first)
    path = registry.DIRECTORY + "/Etatorquevirus.fasta"
    names = [registry.PATH, path]
    assert actions.allowed_path(path) and not actions.allowed_path(registry.DIRECTORY + "/Hetorquevirus.fasta")
    monkeypatch.setattr(actions, "git", lambda *args: b"")
    actions.check_delta(repo.root, "base", names, repo.root, identity_mode="update")
    with pytest.raises(ValueError):
        actions.check_delta(repo.root, "base", names, repo.root, identity_mode="representatives")
    old = {n: (repo.root / n).read_bytes() for n in names}

    def baseline(_repo, op, *args):
        if op == "ls-tree":
            return b"".join(b"100644 blob x\t" + n.encode() + b"\0" for n in old)
        return old[args[0].split(":")[1]]

    monkeypatch.setattr(actions, "git", baseline)
    second = survey(repo, tmp_path / "second", {"AA100002.1": record("AA100002.1", "pig")})
    registry.persist(repo.root, second)
    payload = tmp_path / "sparse"
    (payload / "mirror").mkdir(parents=True)
    shutil.copyfile(repo.root / registry.PATH, payload / registry.PATH)
    actions.check_delta(repo.root, "base", [registry.PATH], payload, identity_mode="update")
    with pytest.raises(ValueError):
        actions.check_delta(repo.root, "base", names, payload, identity_mode="update")
    (payload / registry.DIRECTORY).mkdir()
    (payload / path).write_bytes(old[path].replace(b"CAA", b"CAT"))
    with pytest.raises(ValueError):
        actions.check_delta(repo.root, "base", names, payload, identity_mode="update")
