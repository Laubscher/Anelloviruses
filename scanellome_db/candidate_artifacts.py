"""Download a verified database artifact without executing its contents."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import sys
import tempfile
from urllib.error import HTTPError, URLError
from urllib.parse import urlsplit
from urllib.request import HTTPSHandler, HTTPRedirectHandler, Request, build_opener
import zipfile


REPOSITORY = "Laubscher/Anelloviruses"
WORKFLOW = ".github/workflows/database.yml"
ANNOTATION_WORKFLOW = ".github/workflows/candidate-annotations.yml"
PRODUCER_WORKFLOWS = frozenset({WORKFLOW, ANNOTATION_WORKFLOW})
MAX_ARCHIVE = 1024 * 1024 * 1024
MAX_EXPANDED = 4 * MAX_ARCHIVE
MAX_MEMBER = 512 * 1024 * 1024
MAX_FILES = 100000


def annotation_request_path(name):
    from .config import GENERA

    if not isinstance(name, str):
        return False
    if name in {".github/requests/candidate-annotations/" + g + ".json" for g in GENERA.values()}:
        return True
    import re
    match = re.fullmatch(r"\.github/requests/curation/([A-Za-z]+)/([0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12})\.json", name)
    return bool(match and match[1] in GENERA.values())


def queued_request_path(name):
    from .config import GENERA

    if isinstance(name, str) and re.fullmatch(
            r"\.github/requests/unclassified/[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}\.json", name):
        return True
    if name in (".github/requests/beta-gamma.txt", ".github/requests/identity-pairs.json") or annotation_request_path(name):
        return True
    match = isinstance(name, str) and re.fullmatch(
        r"\.github/requests/(?:target-iq|taxonomy)/([A-Za-z]+)/[0-9a-f]{8}-[0-9a-f]{4}-4[0-9a-f]{3}-[89ab][0-9a-f]{3}-[0-9a-f]{12}\.json", name)
    if match:
        return match[1] in GENERA.values()
    match = isinstance(name, str) and re.fullmatch(
        r"\.github/requests/review-ignored/([A-Za-z]+)/20[0-9]{2}\.[1-9][0-9]*(?:\.rc[1-9][0-9]*)?\.json", name)
    return bool(match and match[1] in GENERA.values())


class ArtifactError(ValueError):
    """A validation error with a fixed message safe to include in reports."""


def require(condition, message):
    if not condition:
        raise ArtifactError(message)


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, request, response, code, message, headers, newurl):
        return None


class HTTPSRedirect(HTTPRedirectHandler):
    def redirect_request(self, request, response, code, message, headers, newurl):
        url = urlsplit(newurl)
        require(url.scheme == "https" and url.hostname and not url.username
                and not url.password, "Unsafe artifact redirect")
        return super().redirect_request(request, response, code, message, headers, newurl)


class GitHub:
    def __init__(self, token):
        self.token = token
        self.api = build_opener(HTTPSHandler(), NoRedirect())
        self.downloads = build_opener(HTTPSHandler(), HTTPSRedirect())

    def request(self, path):
        require(path.startswith("/") and not path.startswith("//"), "Invalid API path")
        headers = {"Accept": "application/vnd.github+json", "User-Agent": "scanellome-db"}
        if self.token:
            headers["Authorization"] = "Bearer " + self.token
        return Request("https://api.github.com/repos/" + REPOSITORY + path, headers=headers)

    def get(self, path):
        with self.api.open(self.request(path), timeout=60) as response:
            raw = response.read(16 * 1024 * 1024 + 1)
        require(len(raw) <= 16 * 1024 * 1024, "API response exceeds size limit")
        return json.loads(raw)

    def download(self, artifact_id, target):
        try:
            response = self.api.open(self.request(f"/actions/artifacts/{artifact_id}/zip"), timeout=60)
        except HTTPError as exc:
            if exc.code not in (301, 302, 303, 307, 308):
                raise
            location = exc.headers.get("Location", "")
            exc.close()
            url = urlsplit(location)
            require(url.scheme == "https" and url.hostname and not url.username
                    and not url.password, "Unsafe artifact download URL")
            # A fresh request prevents forwarding GitHub credentials to blob storage.
            response = self.downloads.open(
                Request(location, headers={"User-Agent": "scanellome-db"}), timeout=60
            )
        size = 0
        with response, Path(target).open("xb") as output:
            while block := response.read(1024 * 1024):
                size += len(block)
                require(size <= MAX_ARCHIVE, "Artifact archive exceeds size limit")
                output.write(block)


def timestamp(value):
    parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
    require(parsed.tzinfo is not None, "Missing timestamp timezone")
    return parsed


def validate_run(run, run_id, expected_attempt=0):
    require(run.get("id") == run_id, "Producer run ID mismatch")
    require(run.get("repository", {}).get("full_name") == REPOSITORY
            and run.get("head_repository", {}).get("full_name") == REPOSITORY,
            "Producer must belong to the same repository")
    require(run.get("path", "").split("@", 1)[0] in PRODUCER_WORKFLOWS,
            "Unexpected producer workflow")
    require(run.get("head_branch") == "dev" and run.get("event") in {"push", "workflow_dispatch"},
            "Producer must be a dev push or manual candidate processing run")
    require(run.get("status") == "completed" and run.get("conclusion") == "success",
            "Producer run has not completed successfully")
    require(isinstance(run.get("head_sha"), str)
            and re.fullmatch(r"[0-9a-f]{40}", run["head_sha"]), "Invalid source revision")
    require(type(run.get("run_attempt")) is int and run["run_attempt"] > 0,
            "Invalid producer run attempt")
    require(not expected_attempt or run["run_attempt"] == expected_attempt,
            "Producer has a different run attempt than the triggering event")


def select_artifact(api, run):
    matches = []
    name = "scanellome-database-" + str(run["id"])
    for page in range(1, 101):
        result = api.get(f"/actions/runs/{run['id']}/artifacts?per_page=100&page={page}")
        artifacts = result["artifacts"]
        matches.extend(item for item in artifacts if item.get("name") == name)
        if len(artifacts) < 100:
            break
    else:
        raise ArtifactError("Too many artifacts in producer run")
    require(len(matches) <= 1, "Multiple matching producer artifacts")
    if not matches:
        return None
    artifact = matches[0]
    require(type(artifact.get("id")) is int and artifact["id"] > 0, "Invalid artifact ID")
    require(not artifact.get("expired", True)
            and timestamp(artifact["expires_at"]) > datetime.now(timezone.utc),
            "Producer artifact has expired")
    require(type(artifact.get("size_in_bytes")) is int
            and 0 < artifact["size_in_bytes"] <= MAX_ARCHIVE, "Artifact size exceeds limit")
    require(isinstance(artifact.get("digest"), str)
            and re.fullmatch(r"sha256:[0-9a-f]{64}", artifact["digest"]),
            "Producer artifact has no SHA256 digest")
    origin = artifact.get("workflow_run", {})
    require(origin.get("id") == run["id"] and origin.get("head_sha") == run["head_sha"]
            and origin.get("head_branch") == "dev", "Artifact source does not match producer")
    require(timestamp(artifact["created_at"]) >= timestamp(run["run_started_at"]),
            "Artifact predates the current producer attempt")
    return artifact


def safe_members(archive):
    members = archive.infolist()
    require(len(members) <= MAX_FILES, "Too many archive entries")
    total, entries = 0, {}
    for member in members:
        name = member.filename
        require(name == member.orig_filename and "\\" not in name and "\x00" not in name,
                "Unsafe archive path")
        path = PurePosixPath(name.rstrip("/"))
        parts = name.rstrip("/").split("/")
        require(not path.is_absolute() and all(p and p not in {".", ".."}
                and ":" not in p and not p.endswith((".", " ")) for p in parts),
                "Unsafe archive path")
        require(not any(re.fullmatch(r"(?:con|prn|aux|nul|com[1-9]|lpt[1-9])(?:\..*)?", p, re.I)
                        for p in parts), "Reserved archive filename")
        key = "/".join(parts).casefold()
        require(key not in entries, "Duplicate or case-colliding archive path")
        mode = stat.S_IFMT(member.external_attr >> 16)
        require(mode in (0, stat.S_IFREG, stat.S_IFDIR)
                and (mode != stat.S_IFDIR or member.is_dir())
                and (mode != stat.S_IFREG or not member.is_dir()),
                "Archive contains a symlink or special file")
        require(not member.flag_bits & 1, "Encrypted archive member")
        total += member.file_size
        require(0 <= member.file_size <= MAX_MEMBER and total <= MAX_EXPANDED,
                "Expanded archive exceeds size limit")
        require(member.file_size <= max(1, member.compress_size) * 2000,
                "Archive compression ratio exceeds limit")
        entries[key] = (member, path)
    for key in entries:
        parent = PurePosixPath(key).parent
        while str(parent) != ".":
            require(str(parent) not in entries or entries[str(parent)][0].is_dir(),
                    "Archive file/directory collision")
            parent = parent.parent
    return list(entries.values())


def extract_archive(path, destination):
    destination = Path(destination)
    require(not destination.exists(), "Extraction directory already exists")
    destination.mkdir()
    try:
        with zipfile.ZipFile(path) as archive:
            entries = safe_members(archive)
            for member, relative in entries:
                target = destination / relative
                if member.is_dir():
                    target.mkdir(parents=True, exist_ok=True)
                    continue
                target.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(member) as source, target.open("xb") as output:
                    copied = 0
                    while block := source.read(1024 * 1024):
                        copied += len(block)
                        require(copied <= member.file_size, "Archive member exceeded declared size")
                        output.write(block)
                require(copied == member.file_size, "Incomplete archive member")
    except BaseException:
        shutil.rmtree(destination)
        raise


def representative_exports(root):
    exports = []
    for path in sorted(Path(root).rglob("run.json")):
        require(path.stat().st_size <= 4 * 1024 * 1024, "Oversized export manifest")
        info = json.loads(path.read_text(encoding="utf-8"))
        require(isinstance(info, dict), "Invalid export manifest")
        if info.get("schema") != "scanellome-representatives-v1":
            continue
        require(info.get("status") not in {"running", "failed"}, "Incomplete representative export")
        require(isinstance(info.get("summary"), dict)
                and type(info["summary"].get("final_representatives")) is int
                and info["summary"]["final_representatives"] > 0,
                "Incomplete representative export summary")
        genus, version = info.get("genus", ""), info.get("version", "")
        require(isinstance(genus, str) and re.fullmatch(r"[A-Za-z]+", genus)
                and isinstance(version, str)
                and re.fullmatch(r"20[0-9]{2}\.[1-9][0-9]*(?:\.rc[1-9][0-9]*)?", version),
                "Invalid representative export genus or version")
        filename = "representatives.preview.fasta" if info.get("preview") else f"{genus}_{version}.fasta"
        fasta = path.parent / filename
        require(fasta.is_file() and fasta.stat().st_size > 0, "Missing representative export FASTA")
        if "candidate_tree" in info:
            snapshot = info["candidate_tree"]
            require(isinstance(snapshot, dict)
                    and snapshot.get("schema") == "scanellome-candidate-tree-snapshot-v1"
                    and snapshot.get("fasta") == "candidate_sequences.fasta",
                    "Invalid candidate tree snapshot")
            sequences = path.parent / snapshot["fasta"]
            require(sequences.is_file() and not sequences.is_symlink()
                    and sequences.stat().st_size <= MAX_MEMBER,
                    "Missing or oversized candidate sequence snapshot")
            require(hashlib.sha256(sequences.read_bytes()).hexdigest() == snapshot.get("sha256"),
                    "Candidate sequence snapshot checksum mismatch")
        exports.append(str(path.relative_to(root)))
    return exports


def committed_source(root, run, api):
    path = Path(root) / "candidate-producer.json"
    if not path.exists():
        return run["head_sha"], None
    require(path.is_file() and not path.is_symlink() and path.stat().st_size <= 16 * 1024 * 1024,
            "Invalid candidate producer manifest")
    producer = json.loads(path.read_text())
    require(isinstance(producer, dict) and producer.get("schema") == "scanellome-candidate-producer-v1"
            and producer.get("status") in {"committed", "unchanged"} and producer.get("persisted") is True,
            "Candidate state was not successfully persisted")
    require(type(producer.get("run_id")) is int and type(producer.get("run_attempt")) is int
            and producer["run_id"] == run["id"] and producer["run_attempt"] == run["run_attempt"]
            and producer.get("origin_sha") == run["head_sha"], "Candidate commit does not belong to this producer run")
    prepared = producer.get("prepared_attempt", run["run_attempt"])
    committed = producer.get("commit_attempt", run["run_attempt"])
    require(type(prepared) is int and type(committed) is int
            and 0 < prepared <= committed <= run["run_attempt"]
            and ("commit_attempt" not in producer or producer["status"] == "committed"),
            "Inconsistent candidate preparation and commit attempts")
    from .config import GENERA
    require(isinstance(producer.get("genera", []), list)
            and all(genus in GENERA.values() for genus in producer.get("genera", [])),
            "Invalid committed candidate genus list")
    base, source = producer.get("base_sha"), producer.get("source_sha")
    require(all(isinstance(value, str) and re.fullmatch(r"[0-9a-f]{40}", value) for value in (base, source)),
            "Invalid committed candidate revision")
    for earlier, later in ((run["head_sha"], base), (base, source), (source, "dev")):
        if earlier == later:
            continue
        comparison = api.get(f"/compare/{earlier}...{later}")
        require(comparison.get("status") in {"ahead", "identical"}
                and comparison.get("merge_base_commit", {}).get("sha") == earlier,
                "Candidate commit is outside the trusted producer ancestry")
    if source != base:
        parent = producer.get("commit_parent_sha", base)
        require(isinstance(parent, str) and re.fullmatch(r"[0-9a-f]{40}", parent),
                "Invalid candidate commit parent")
        if parent != base:
            advancement = api.get(f"/compare/{base}...{parent}")
            changes = advancement.get("files")
            require(advancement.get("status") == "ahead"
                    and advancement.get("merge_base_commit", {}).get("sha") == base
                    and isinstance(changes, list) and 0 < len(changes) < 300
                    and all(queued_request_path(row.get("filename"))
                            and row.get("status") in {"added", "modified"}
                            and not row.get("previous_filename") for row in changes),
                    "Candidate commit parent includes changes beyond annotation requests")
            tree = api.get(f"/git/trees/{parent}?recursive=1")
            require(tree.get("truncated") is False and isinstance(tree.get("tree"), list),
                    "Cannot verify candidate parent request files")
            entries = {row.get("path"): row for row in tree["tree"]}
            require(all(entries.get(row["filename"], {}).get("type") == "blob"
                        and entries[row["filename"]].get("mode") in {"100644", "100755"}
                        for row in changes), "Candidate parent requests are not regular files")
        commit = api.get("/commits/" + source)
        require([row["sha"] for row in commit.get("parents", [])] == [parent],
                "Candidate commit parent differs from the producer baseline")
        message = commit.get("commit", {}).get("message", "").splitlines()
        require(all(line in message for line in (
            f"Producer-Run: {run['id']}", f"Producer-Attempt: {committed}",
            "Producer-Origin: " + run["head_sha"])), "Candidate commit lacks producer provenance")
    return source, producer


def output_paths(destination, provenance):
    destination, provenance = Path(destination).absolute(), Path(provenance).absolute()
    for target in (destination, provenance):
        require(not os.path.lexists(target), "Output path already exists")
        require(not any(p.is_symlink() for p in target.parents), "Output parent is a symlink")
    require(destination != provenance and destination not in provenance.parents
            and provenance not in destination.parents, "Keep provenance separate from extracted input")
    return destination, provenance


def prepare(run_id, destination, provenance, *, consumer_sha, api, expected_attempt=0):
    require(type(run_id) is int and run_id > 0, "Expected a positive producer run ID")
    require(re.fullmatch(r"[0-9a-f]{40}", consumer_sha), "Invalid consumer revision")
    require(type(expected_attempt) is int and expected_attempt >= 0, "Invalid expected run attempt")
    destination, provenance = output_paths(destination, provenance)
    run = api.get(f"/actions/runs/{run_id}")
    validate_run(run, run_id, expected_attempt)
    artifact = select_artifact(api, run)
    info = dict(schema="scanellome-candidate-provenance-v1", repository=REPOSITORY,
                source_run_id=run_id, source_run_attempt=run["run_attempt"],
                source_sha=run["head_sha"], consumer_sha=consumer_sha,
                source_workflow=run["path"].split("@", 1)[0], ready=False, exports=[],
                source_run_url=f"https://github.com/{REPOSITORY}/actions/runs/{run_id}")
    if artifact:
        destination.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix=".candidate-artifact-", dir=destination.parent) as tmp:
            archive, extracted = Path(tmp) / "artifact.zip", Path(tmp) / "input"
            api.download(artifact["id"], archive)
            require(archive.stat().st_size <= MAX_ARCHIVE, "Artifact archive exceeds size limit")
            checksum = hashlib.sha256()
            with archive.open("rb") as stream:
                while block := stream.read(1024 * 1024):
                    checksum.update(block)
            digest = checksum.hexdigest()
            require("sha256:" + digest == artifact["digest"], "Artifact SHA256 mismatch")
            extract_archive(archive, extracted)
            exports = representative_exports(extracted)
            source, producer = committed_source(extracted, run, api)
            latest = api.get(f"/actions/runs/{run_id}")
            validate_run(latest, run_id, run["run_attempt"])
            require(latest["head_sha"] == run["head_sha"], "Producer revision changed during download")
            require(latest["path"].split("@", 1)[0] == info["source_workflow"],
                    "Producer workflow changed during download")
            info.update(artifact_id=artifact["id"], artifact_name=artifact["name"],
                        artifact_sha256=digest, exports=exports, ready=bool(exports),
                        source_sha=source, origin_sha=run["head_sha"], producer=producer)
            extracted.rename(destination)
        if not info["ready"]:
            info["skip_reason"] = "Producer artifact contains no completed representative exports"
    else:
        info["skip_reason"] = "Producer run has no database artifact"
    provenance.parent.mkdir(parents=True, exist_ok=True)
    with provenance.open("x", encoding="utf-8") as stream:
        json.dump(info, stream, indent=2)
        stream.write("\n")
    return info


def public_error(exc):
    if isinstance(exc, ArtifactError):
        return str(exc)
    if isinstance(exc, HTTPError):
        return f"GitHub artifact request failed (HTTP {exc.code})"
    if isinstance(exc, URLError):
        return "GitHub artifact request failed; check access and network"
    if isinstance(exc, json.JSONDecodeError):
        return "Invalid JSON in GitHub metadata or an export manifest"
    if isinstance(exc, zipfile.BadZipFile):
        return "Invalid artifact ZIP archive"
    if isinstance(exc, OSError):
        return "Cannot read or write artifact data; check paths, permissions and storage"
    return "Artifact metadata or extraction failed validation"


def failure_report(path, run_id, consumer_sha, message):
    path = Path(path)
    require(not os.path.lexists(path), "Diagnostic output path already exists")
    require(not any(p.is_symlink() for p in path.parents), "Diagnostic parent is a symlink")
    path.parent.mkdir(parents=True, exist_ok=True)
    report = dict(schema="scanellome-candidate-artifact-error-v1", status="failed",
                  source_run_id=run_id, error=message)
    if re.fullmatch(r"[0-9a-f]{40}", consumer_sha):
        report["consumer_sha"] = consumer_sha
    with path.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-id", type=int, required=True)
    parser.add_argument("--run-attempt", type=int, default=0,
                        help="Expected triggering attempt; 0 selects the current successful attempt")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--provenance", type=Path, required=True)
    parser.add_argument("--consumer-sha", required=True)
    args = parser.parse_args(argv)
    try:
        output_paths(args.out, args.provenance)
    except (ValueError, OSError) as exc:
        print("Candidate artifact validation failed: " + public_error(exc), file=sys.stderr)
        return 1
    try:
        info = prepare(args.run_id, args.out, args.provenance, consumer_sha=args.consumer_sha,
                       api=GitHub(os.environ.get("GH_TOKEN", "")), expected_attempt=args.run_attempt)
    except (ValueError, OSError, KeyError, TypeError, RuntimeError, zipfile.BadZipFile) as exc:
        message = public_error(exc)
        print("Candidate artifact validation failed: " + message, file=sys.stderr)
        try:
            failure_report(args.provenance, args.run_id, args.consumer_sha, message)
        except (ValueError, OSError):
            print("Could not save the diagnostic without overwriting an existing path", file=sys.stderr)
        return 1
    if os.environ.get("GITHUB_OUTPUT"):
        with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
            stream.write(f"source_sha={info['source_sha']}\nready={str(info['ready']).lower()}\n")
            stream.write("publish_ready=" + str(bool(info.get("producer")
                         and (info["ready"] or info["producer"].get("genera")))).lower() + "\n")
            changes = (info.get("producer") or {}).get("changes", [])
            if any(isinstance(row, dict) and row.get("path") in (
                    "candidates/Unclassified/review.json", "candidates/Unclassified/samples.json")
                   for row in changes):
                stream.write("unclassified_changed=true\n")
    if not info["ready"]:
        print(info["skip_reason"])
        if os.environ.get("GITHUB_STEP_SUMMARY"):
            with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
                stream.write("Candidate trees skipped: " + info["skip_reason"] + ".\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
