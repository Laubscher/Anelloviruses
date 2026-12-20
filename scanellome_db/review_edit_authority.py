"""Verify record changes against the committed request before restoring an artifact."""

import json
from pathlib import Path
import tempfile

from .candidate_actions import ICTV_TABLE, REVIEW_REQUESTS, file_digest, git
from .candidate_artifacts import annotation_request_path, require
from .candidate_state import load_candidate, review_table, sha
from .core import accession, records
from .metadata import accession_filename, fields, group_name, species_name
from .registry import Entry, json_bytes, parse, reason_code
from .repository import Repository
from .review_edit import correction_host, eligible_corrections, validate_correction, verify_correction


DENIED = "Existing database sequences cannot be replaced or deleted without a committed review"
MISMATCH = "Changes do not match the submitted review request"


def review_fields(request):
    if request["action"] == "review_batch":
        from .review_batch import validate_batch
        return validate_batch(request)
    from .review_recheck import validate_request

    validate_request(request)
    if request["action"] == "recheck":
        return {"review_ids"}
    return {"review_id"} | (request.keys() & {"host", "monitor"})


def _trigger(repo, info, env, push):
    origin, base = info["origin_sha"], info["base_sha"]
    parents = git(repo, "show", "-s", "--format=%P", origin).decode().split()
    if len(parents) != 1 or env is not None and env.get("GITHUB_EVENT_NAME") != "push":
        return None
    parent, = parents
    diff = git(repo, "diff", "--no-renames", "--name-status", "-z", parent, origin)
    parts = diff.split(b"\0")
    if len(parts) != 3 or parts[0] != b"A":
        return None
    name = parts[1].decode()
    if not name.startswith(".github/requests/curation/") or not annotation_request_path(name):
        return None
    require(git(repo, "ls-tree", origin, "--", name).startswith(b"100644 blob ")
            and int(git(repo, "cat-file", "-s", origin + ":" + name)) <= 65536, MISMATCH)
    data = git(repo, "show", origin + ":" + name)
    request = json.loads(data)
    action = request.get("action")
    monitored_release = action == "release" and "monitor" in request
    queued_release = False
    if action == "release" and not monitored_release and origin != base and request.get("review_id"):
        digest = sha(git(repo, "show", base + ":candidates/" + Path(name).parent.name + "/state.json"))
        queued_release = digest != request.get("expected_state_sha256")
    if action not in REVIEW_REQUESTS and action != "correct_orf1" and not (monitored_release or queued_release):
        return None
    require(not push or env is not None, MISMATCH)
    if env is not None:
        require(env.get("GITHUB_ACTOR") and env.get("GITHUB_SHA") == origin, MISMATCH)
        if env.get("GITHUB_EVENT_PATH"):
            event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
            require(event.get("after") == origin and event.get("before") == parent, MISMATCH)
    allowed = {"action", "genus", "schema", "request_id", "expected_state_sha256"}
    if action in REVIEW_REQUESTS:
        require(env is not None and env.get("GITHUB_EVENT_PATH"), MISMATCH)
        allowed |= review_fields(request)
    elif monitored_release or queued_release:
        require(env is not None and env.get("GITHUB_EVENT_PATH"), MISMATCH)
        allowed |= {"review_id", "species"}
        if monitored_release:
            require(request["monitor"] is True, MISMATCH)
            allowed.add("monitor")
        else:
            from .queued_recheck import current_request
            request = current_request(repo, request, origin, base, digest)
    else:
        allowed |= {"review_id", "sequence_sha256", "sequence", "note"}
        if "host" in request:
            allowed.add("host")
        validate_correction(request)
    require(set(request) == allowed
            and request["schema"] == "scanellome-candidate-curation-request-v1"
            and request["request_id"] == Path(name).stem and request["genus"] == Path(name).parent.name
            and git(repo, "show", base + ":" + name) == data, MISMATCH)
    return request


def _verify(repo, base, info, request, env, source, original, current, files):
    from .review_recheck import normalized_bundle
    from .review_monitor import update_monitors

    genus, key, seq = request["genus"], request["review_id"], request["sequence"]
    expected = parse(git(repo, "show", base + ":src/accessions.tsv"))
    original = normalized_bundle(original, expected)
    acc = eligible_corrections(genus, original, allow_missing_host="host" in request).get(key)
    require(acc and original["state_sha256"] == request["expected_state_sha256"]
            and current["state"].get("parent_state_sha256") == original["state_sha256"]
            and current["state"]["generation"] == original["state"]["generation"] + 1, MISMATCH)
    prior = json.loads(original["files"]["review.json"])
    require(prior["records"][key]["sequence_sha256"] == request["sequence_sha256"], MISMATCH)
    path = Path(source)
    old = expected[acc]
    existing = [n for n in files if n.startswith("src/db_") and not n.startswith("src/db_Group")
                and n.endswith(".fasta") and Path(n).name.split(".")[0] == acc]
    if old.in_database:
        require("host" not in request and old.status == "integrated" and existing == [source] and
                acc in json.loads(original["files"]["members.json"]), MISMATCH)
        (header, previous), = records(git(repo, "show", base + ":" + source).decode())
        require(accession(header) == acc and sha(previous.encode()) == request["sequence_sha256"], MISMATCH)
    else:
        header = acc
        host = correction_host(Repository(repo), original, acc, request)
        require(old.status == "review" and not existing and source not in files and host
                and old.reason == reason_code(prior["records"][key]["reasons"][0])
                and acc not in json.loads(original["files"]["members.json"])
                and path.name == accession_filename(Repository(repo), acc, host)
                and git(repo, "ls-tree", base, "--", str(path.parent)).startswith(b"040000 tree "), MISMATCH)
        attrs, = [fields(h) for h, _ in records(current["files"]["all_sequences.fasta"].decode())
                  if accession(h) == acc]
        require(attrs["GENUS"] == genus and attrs["HOST"] == host
                and attrs["GROUP"] == group_name(genus, path.parent.parent.name)
                and attrs["SPECIES"] == species_name(genus, path.parent.name), MISMATCH)
    require((repo / source).read_bytes() == f">{header}\n{seq}\n".encode("ascii"), MISMATCH)
    expected[acc] = Entry("integrated", "orf1_correction", True, old.in_history if old.in_database else True,
                          old.source + "|candidate_review")
    raw = (repo / "src/accessions.tsv").read_bytes()
    require(parse(raw) == expected and (repo / "src/accessions.json").read_bytes() == json_bytes(raw), MISMATCH)
    ledger = json.loads(current["files"]["review.json"])
    actor = env["GITHUB_ACTOR"] if env else ledger["decisions"][-1].get("actor")
    record = {k: v for k, v in request.items() if k != "sequence"}
    reps = json.loads(original["files"]["tree_snapshot.json"])["representatives"]
    record.update(actor=actor, origin=info["origin_sha"], run_id=str(info["run_id"]), accession=acc,
                  revised_sha256=sha(seq.encode()), path=source, was_representative=acc in reps)
    require(actor and all(d.get("request_id") != request["request_id"] for d in prior.get("decisions", [])), MISMATCH)
    prior.setdefault("decisions", []).append(record)
    for row in prior["records"].values():
        if row["status"] == "open" and row["accession"] == acc:
            row.update(status="superseded", resolution=record)
    update_monitors(prior, current["files"], previous=original["files"])
    require(ledger == prior, MISMATCH)
    verify_correction(current, request, ledger, json.loads(current["files"]["members.json"]))


def _checkout_individuals(stage, base, request, original, files):
    genus = request["genus"]
    ledger = json.loads(original["files"]["review.json"])
    members = json.loads(original["files"]["members.json"])
    keys = [item["review_id"] for item in request.get("decisions", [request])]
    require(all(key in ledger["records"] for key in keys), MISMATCH)
    wanted = {ledger["records"][key]["accession"] for key in keys} & members.keys()
    paths = {}
    for name in files:
        if not name.startswith("src/db_" + genus + "-") or not name.endswith(".fasta"):
            continue
        path = Path(name)
        acc = path.name.split(".")[0]
        if acc in wanted:
            require(len(path.parts) == 4 and acc not in paths, MISMATCH)
            paths[acc] = name
    require(paths.keys() == wanted, MISMATCH)
    if paths:
        git(stage, "--literal-pathspecs", "checkout", base, "--", *paths.values())
        for name in paths.values():
            require(file_digest(stage, name), MISMATCH)


def _verify_review(stage, info, request, env, sources, original, current, files):
    from .queued_recheck import current_request
    from .review_recheck import verify_transition

    base, origin, genus = info["base_sha"], info["origin_sha"], request["genus"]
    require(original and current and info["cycle_status"] == "ready" and info["genera"] == [genus], MISMATCH)
    if request["expected_state_sha256"] != original["state_sha256"]:
        request = current_request(stage, request, origin, base, original["state_sha256"])
    else:
        require(git(stage, "show", f"{origin}:candidates/{genus}/state.json") == original["files"]["state.json"],
                MISMATCH)
    ledger = json.loads(current["files"]["review.json"])
    decision = dict(request, actor=env["GITHUB_ACTOR"], origin=origin, run_id=str(info["run_id"]))
    require(ledger.get("decisions", [])[-1:] == [decision]
            and current["files"]["review.tsv"] == review_table(ledger), MISMATCH)
    before = parse(git(stage, "show", base + ":src/accessions.tsv"))
    raw = (stage / "src/accessions.tsv").read_bytes()
    after = parse(raw)
    index = stage / "src/accessions.json"
    if before != after or index.exists():
        require(index.is_file() and index.read_bytes() == json_bytes(raw), MISMATCH)
    repo = Repository(stage)
    action = request["action"]
    if action == "review_batch":
        from .review_batch import verify_batch
        records_before = json.loads(original["files"]["review.json"])["records"]
        new_species = any(item["action"] == "release"
                          and records_before[item["review_id"]]["reasons"] == ["no_hit"]
                          for item in request["decisions"])
        require(new_species == any(change["path"] == ICTV_TABLE for change in info["changes"]), MISMATCH)
        verify_batch(repo, original, current, decision, before, after, files, sources)
    else:
        accepted = verify_transition(repo, original, current, decision, before, after)
        if action == "accept_review":
            from .review_batch_verify import verify_members
            require(accepted, MISMATCH)
            acc, seq, host, species = accepted
            verify_members(repo, original, current, {acc: (seq, host, species)}, set(), files, sources)
        else:
            require(accepted is None, MISMATCH)
    prior = original["state"]
    state = current["state"]
    expected = dict(prior, base_commit=base, generation=prior["generation"] + 1,
                    parent_state_sha256=original["state_sha256"],
                    review_sha256=state["review_sha256"], review_tsv_sha256=state["review_tsv_sha256"])
    if action in {"accept_review", "review_batch"}:
        for key in ("representatives_sha256", "all_sequences_sha256", "tree_snapshot_sha256",
                    "members_sha256", "counts"):
            expected[key] = state[key]
        if "annotations_sha256" in prior:
            expected["annotations_sha256"] = state.get("annotations_sha256")
    require(state == expected, MISMATCH)


def _verify_release(repo, info, payload, request, old, watch):
    changes = {item["path"]: item["sha256"] for item in info["changes"]}
    sources = [name for name in changes if name.startswith("src/db_")]
    require(len(sources) == 1 and sources[0].startswith("src/db_" + request["genus"] + "-")
            and not git(repo, "ls-tree", info["base_sha"], "--", sources[0]), MISMATCH)
    name, = sources
    path = Path(name)
    species = request["species"]
    if old["reasons"] == ["no_hit"]:
        from .no_hit_review import split_target
        _, species, _ = split_target(request["genus"], species)
        require(ICTV_TABLE in changes, MISMATCH)
    else:
        result = old.get("recombination", {})
        require(old["reasons"] == ["multiple_species"] and species in result.get("species", [])
                and result.get("status") in {"signal", "no_signal"}
                and result.get("sequence_sha256") == old["sequence_sha256"]
                and path.name == accession_filename(Repository(repo), old["accession"], result["host"])
                and git(repo, "ls-tree", info["base_sha"], "--", str(path.parent)), MISMATCH)
    if request.get("monitor"):
        require(species == watch.get("species") and watch.get("review_id") == request["review_id"]
                and old["sequence_sha256"] == watch.get("sequence_sha256"), MISMATCH)
    else:
        require(not watch and old["reasons"] == ["multiple_species"], MISMATCH)
    require(path.parent.name == species and changes[name] and file_digest(payload, name) == changes[name], MISMATCH)
    lines = (payload / path).read_bytes().splitlines()
    require(len(lines) == 2 and lines[0] == b">" + old["accession"].encode()
            and sha(lines[1]) == old["sequence_sha256"], MISMATCH)


def _guard_unrequested_decisions(repo, info, payload, release=None, env=None):
    def protected(ledger):
        return [item for item in ledger.get("decisions", [])
                if item.get("action") in REVIEW_REQUESTS or item.get("action") == "release" and "monitor" in item]

    pending = release is not None
    for row in info["changes"]:
        name = row["path"]
        if not row["sha256"] or not name.endswith("/review.json"):
            continue
        require(file_digest(payload, name) == row["sha256"], MISMATCH)
        ledger = json.loads((payload / name).read_bytes())
        selected = pending and name == f"candidates/{release['genus']}/review.json"
        decisions = protected(ledger)
        if not decisions and not selected:
            continue
        base = info["base_sha"]
        require(git(repo, "ls-tree", base, "--", name), MISMATCH)
        prior = json.loads(git(repo, "show", base + ":" + name))
        expected = protected(prior)
        if selected:
            pending = False
            decision = dict(release, actor=env["GITHUB_ACTOR"], origin=info["origin_sha"], run_id=str(info["run_id"]))
            key = release["review_id"]
            old = prior["records"].get(key, {})
            state_name = f"candidates/{release['genus']}/state.json"
            require(sha(git(repo, "show", base + ":" + state_name)) == release["expected_state_sha256"]
                    and old.get("status") == "open" and "orf1" in old.get("kinds", ())
                    and ledger["records"].get(key) == dict(old, status="validated", resolution=decision)
                    and ledger["decisions"] == prior.get("decisions", []) + [decision], MISMATCH)
            _verify_release(repo, info, payload, release, old, ledger.get("monitored", {}).get(old["accession"], {}))
            if release.get("monitor"):
                expected.append(decision)
            else:
                for sibling, row in prior["records"].items():
                    if row["accession"] == old["accession"] and row["status"] == "open":
                        require(ledger["records"].get(sibling) == dict(row, status="validated", resolution=decision),
                                MISMATCH)
        require(decisions == expected, MISMATCH)
    require(not pending, MISMATCH)


def verify_database_edits(repo, info, payload, env, push):
    names = [row["path"] for row in info["changes"]]
    sources = [s for s in names if s.startswith("src/db_")]
    request = _trigger(repo, info, env, push)
    action = request["action"] if request else None
    if request is None or action == "release":
        _guard_unrequested_decisions(repo, info, payload, request, env)
        if action == "release":
            request = None
    if not sources and action not in REVIEW_REQUESTS:
        require(request is None, MISMATCH)
        return
    require(all(row["sha256"] for row in info["changes"] if row["path"].startswith("src/db_")), DENIED)
    base = info["base_sha"]
    files = set(git(repo, "ls-tree", "-r", "--name-only", "-z", base, "--", "src").decode().split("\0"))
    existing = sorted(files.intersection(sources))
    if not request and not existing:
        return
    genera = {Path(name).parts[1][3:].split("-")[0] for name in existing}
    if action in REVIEW_REQUESTS:
        genus = request["genus"]
        prefix = f"candidates/{genus}/"
        required = {prefix + "review.json", prefix + "state.json"}
        allowed = {prefix + "review.tsv", "src/accessions.tsv", "src/accessions.json"}
        if action in {"accept_review", "review_batch"}:
            require(len(sources) <= len(request.get("decisions", [request])) and
                    all(name not in files and name.startswith("src/db_" + genus + "-") for name in sources), MISMATCH)
            allowed.update({*sources, prefix + "members.json", prefix + "all_sequences.fasta",
                            prefix + "tree_snapshot.json", prefix + "representatives.fasta", prefix + "annotations.json"})
            if action == "review_batch":
                # check_delta verifies the exact append against the committed no-hit choices.
                allowed.add(ICTV_TABLE)
            if sources:
                required.update({"src/accessions.tsv", "src/accessions.json", prefix + "members.json",
                                 prefix + "all_sequences.fasta", prefix + "tree_snapshot.json"})
        require(required <= set(names) <= required | allowed, MISMATCH)
        genera = {genus}
    elif request:
        genus = request["genus"]
        prefix = f"candidates/{genus}/"
        require(len(sources) == 1 and sources[0].startswith("src/db_" + genus + "-")
                and {"src/accessions.tsv", "src/accessions.json", prefix + "review.json",
                     prefix + "members.json", prefix + "state.json"} <= set(names)
                and all(n in (sources[0], "src/accessions.tsv", "src/accessions.json") or
                        n.startswith(prefix) and "/" not in n[len(prefix):] for n in names), MISMATCH)
        genera = {genus}
    else:
        require(all(f"candidates/{g}/review.json" in names for g in genera), DENIED)

    # Keep verification separate from the checkout used to create the commit.
    with tempfile.TemporaryDirectory(prefix="candidate-review-") as tmp:
        stage = Path(tmp)
        git(repo, "clone", "--quiet", "--shared", "--no-checkout", "--", str(repo), str(stage))
        git(stage, "checkout", base, "--", "src/accessions.tsv", "src/lookUpTable/HOST.csv",
            *("candidates/" + g for g in sorted(genera)))
        original = load_candidate(stage, genus) if request else None
        if action in {"accept_review", "review_batch"}:
            require(original and ("annotations.json" in original["files"] or
                    f"candidates/{genus}/annotations.json" not in names), MISMATCH)
            git(stage, "checkout", base, "--", "src/lookUpTable/ICTV.csv")
            _checkout_individuals(stage, base, request, original, files)
        for row in info["changes"]:
            name = row["path"]
            if not (name in sources or name.startswith("src/accessions.") or
                    (action == "review_batch" and name == ICTV_TABLE) or
                    name.startswith("candidates/") and Path(name).parts[1] in genera):
                continue
            require(row["sha256"] and file_digest(payload, name) == row["sha256"], MISMATCH)
            file_digest(stage, name)
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((payload / name).read_bytes())
        if action in REVIEW_REQUESTS:
            _verify_review(stage, info, request, env, sources, original, load_candidate(stage, genus), files)
        elif request:
            _verify(stage, base, info, request, env, sources[0], original, load_candidate(stage, genus), files)
        else:
            from .start_revision import verify_replacement
            for source in existing:
                verify_replacement(stage, base, source, names)
    return request
