"""Verify record changes against the committed request before restoring an artifact."""

import json
from pathlib import Path
import tempfile

from .candidate_actions import file_digest, git
from .candidate_artifacts import annotation_request_path, require
from .candidate_state import load_candidate, review_table, sha
from .core import accession, records
from .metadata import accession_filename, fields, group_name, species_name
from .registry import Entry, json_bytes, parse, reason_code
from .repository import Repository
from .review_edit import correction_host, eligible_corrections, validate_correction, verify_correction


DENIED = "Existing database sequences cannot be replaced or deleted without a committed review"
MISMATCH = "Changes do not match the submitted review request"
RECHECK = {"recheck", "accept_review"}


def recheck_fields(request):
    from .review_recheck import validate_request

    validate_request(request)
    if request["action"] == "recheck":
        return {"review_ids"}
    return {"review_id", "host"} if "host" in request else {"review_id"}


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
    if action not in RECHECK and action != "correct_orf1":
        return None
    require(not push or env is not None, MISMATCH)
    if env is not None:
        require(env.get("GITHUB_ACTOR") and env.get("GITHUB_SHA") == origin, MISMATCH)
        if env.get("GITHUB_EVENT_PATH"):
            event = json.loads(Path(env["GITHUB_EVENT_PATH"]).read_bytes())
            require(event.get("after") == origin and event.get("before") == parent, MISMATCH)
    allowed = {"action", "genus", "schema", "request_id", "expected_state_sha256"}
    if action in RECHECK:
        require(env is not None and env.get("GITHUB_EVENT_PATH"), MISMATCH)
        allowed |= recheck_fields(request)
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
    require(ledger == prior, MISMATCH)
    verify_correction(current, request, ledger, json.loads(current["files"]["members.json"]))


def _verify_accept(repo, source, files, genus, original, current, accepted):
    acc, seq, host, species = accepted
    root, folder, filename = Path(source).parts[1:]
    database = [Path(p) for p in files if p.startswith("src/db_")
                and not p.startswith("src/db_Group") and p.endswith(".fasta")]
    locations = {p.parent for p in database if p.parent.name == species}
    require(locations == {Path(source).parent} and folder == species
            and filename == accession_filename(repo, acc, host)
            and not any(p.name.split(".")[0] == acc for p in database)
            and (repo.root / source).read_bytes() == f">{acc}\n{seq}\n".encode("ascii"), MISMATCH)
    previous = json.loads(original["files"]["members.json"])
    members = json.loads(current["files"]["members.json"])
    member = members.pop(acc, {})
    require(acc not in previous and members == previous and member.get("status") == "eligible"
            and member.get("sequence_sha256") == sha(seq.encode()), MISMATCH)
    for name in ("all_sequences.fasta", "representatives.fasta"):
        before = {accession(h): (h, s) for h, s in records(original["files"][name].decode())}
        after = {accession(h): (h, s) for h, s in records(current["files"][name].decode())}
        if name == "representatives.fasta":
            require(member.get("representative") in after, MISMATCH)
        changed = after.pop(acc, None)
        require(acc not in before and before == after, MISMATCH)
        if name == "all_sequences.fasta":
            require(changed and changed[1] == seq
                    and member.get("record_sha256") == sha((changed[0] + "\n" + seq).encode()), MISMATCH)
            tags = fields(changed[0])
            require(tags["GENUS"] == genus and tags["HOST"] == host
                    and tags["GROUP"] == group_name(genus, root)
                    and tags["SPECIES"] == species_name(genus, folder), MISMATCH)
    old = json.loads(original["files"]["tree_snapshot.json"])
    new = json.loads(current["files"]["tree_snapshot.json"])
    require(all(old.get(k) == new.get(k) for k in
                ("published_representatives", "published_fasta_sha256", "omitted_records")), MISMATCH)


def _verify_recheck(stage, info, request, env, sources, original, current, files):
    from .review_recheck import verify_transition

    base, origin, genus = info["base_sha"], info["origin_sha"], request["genus"]
    require(original and current and info["cycle_status"] == "ready" and info["genera"] == [genus]
            and original["state_sha256"] == request["expected_state_sha256"]
            and git(stage, "show", f"{origin}:candidates/{genus}/state.json") == original["files"]["state.json"],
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
    accepted = verify_transition(repo, original, current, decision, before, after)
    prior = original["state"]
    state = current["state"]
    counts = dict(prior["counts"], open_review=sum(row["status"] == "open" for row in ledger["records"].values()))
    expected = dict(prior, base_commit=base, generation=prior["generation"] + 1,
                    parent_state_sha256=original["state_sha256"], counts=counts,
                    review_sha256=state["review_sha256"], review_tsv_sha256=state["review_tsv_sha256"])
    if request["action"] == "accept_review":
        require(accepted, MISMATCH)
        _verify_accept(repo, sources[0], files, genus, original, current, accepted)
        for key in ("representatives_sha256", "all_sequences_sha256", "tree_snapshot_sha256", "members_sha256"):
            expected[key] = state[key]
        tree = json.loads(current["files"]["tree_snapshot.json"])
        counts.update(representatives=len(tree["representatives"]), eligible_sequences=counts["eligible_sequences"] + 1,
                      tree_sequences=counts["tree_sequences"] + 1)
    else:
        require(accepted is None, MISMATCH)
    require(state == expected, MISMATCH)


def _guard_unrequested_decisions(repo, info, payload):
    for row in info["changes"]:
        name = row["path"]
        if not row["sha256"] or not name.endswith("/review.json"):
            continue
        require(file_digest(payload, name) == row["sha256"], MISMATCH)
        ledger = json.loads((payload / name).read_bytes())
        protected = [item for item in ledger.get("decisions", []) if item.get("action") in RECHECK]
        if protected:
            require(git(repo, "ls-tree", info["base_sha"], "--", name), MISMATCH)
            prior = json.loads(git(repo, "show", info["base_sha"] + ":" + name))
            require(protected == [item for item in prior.get("decisions", [])
                                  if item.get("action") in RECHECK], MISMATCH)


def verify_database_edits(repo, info, payload, env, push):
    names = [row["path"] for row in info["changes"]]
    sources = [s for s in names if s.startswith("src/db_")]
    request = _trigger(repo, info, env, push)
    action = request["action"] if request else None
    if request is None:
        _guard_unrequested_decisions(repo, info, payload)
    if not sources and action != "recheck":
        require(request is None, MISMATCH)
        return
    require(all(row["sha256"] for row in info["changes"] if row["path"].startswith("src/db_")), DENIED)
    base = info["base_sha"]
    files = set(git(repo, "ls-tree", "-r", "--name-only", "-z", base, "--", "src").decode().split("\0"))
    existing = sorted(files.intersection(sources))
    if not request and not existing:
        return
    genera = {Path(name).parts[1][3:].split("-")[0] for name in existing}
    if action in RECHECK:
        genus = request["genus"]
        prefix = f"candidates/{genus}/"
        required = {prefix + "review.json", prefix + "state.json"}
        allowed = {prefix + "review.tsv", "src/accessions.tsv", "src/accessions.json"}
        if action == "accept_review":
            require(len(sources) == 1 and sources[0] not in files
                    and sources[0].startswith("src/db_" + genus + "-"), MISMATCH)
            required.update({sources[0], "src/accessions.tsv", "src/accessions.json", prefix + "members.json",
                             prefix + "all_sequences.fasta", prefix + "tree_snapshot.json"})
            allowed.add(prefix + "representatives.fasta")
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
        for row in info["changes"]:
            name = row["path"]
            if not (name in sources or name.startswith("src/accessions.") or
                    name.startswith("candidates/") and Path(name).parts[1] in genera):
                continue
            require(row["sha256"] and file_digest(payload, name) == row["sha256"], MISMATCH)
            file_digest(stage, name)
            target = stage / name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((payload / name).read_bytes())
        if action in RECHECK:
            _verify_recheck(stage, info, request, env, sources, original, load_candidate(stage, genus), files)
        elif request:
            _verify(stage, base, info, request, env, sources[0], original, load_candidate(stage, genus), files)
        else:
            from .start_revision import verify_replacement
            for source in existing:
                verify_replacement(stage, base, source, names)
