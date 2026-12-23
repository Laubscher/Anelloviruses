"""Resume verified IQ-TREE pauses in candidate and public tree runs."""
from collections import Counter
import json
import os
import re
import subprocess
import time

REPO = "Laubscher/Anelloviruses"
MOLECULE = ".github/workflows/public-molecule.yml"
WORKFLOWS = {
    ".github/workflows/candidate-trees.yml": ("dev", {"workflow_dispatch", "workflow_run"}),
    ".github/workflows/candidate-iq-genera.yml": ("dev", {"workflow_dispatch"}),
    ".github/workflows/candidate-iq-ignored.yml": ("dev", {"push"}),
    ".github/workflows/public-iq.yml": ("main", {"workflow_dispatch"}),
    ".github/workflows/prerelease-genus.yml": ("main", {"push"}),
    MOLECULE: ("main", {"workflow_dispatch"}),
}
MAX_RETRIES = {"main": 20, "dev": 5}
READ_DELAYS = (2, 4, 8)
JOB_PAGE_SIZE = 25
PAUSE_STEP = "Stop publication and make a paused job retryable"
JOB = re.compile(r"(?:.* / )?([a-z0-9-]+) / IQ-TREE 2 (nucleotides / nt|proteins / aa)")
PUBLIC_GENERA = {"alpha", "beta", "gamma", "he", "sade", "yod", "lamed", "mem", "samek"}
PUBLIC_TITLE = re.compile(r"Public IQ-TREE / ([a-z]+)")
MOLECULE_TITLE = re.compile(r"Public IQ-TREE / ([a-z]+) / (nt|aa) / ([1-9][0-9]{0,18}) / ([1-9][0-9]{0,18})")
MOLECULE_JOB = re.compile(r"IQ-TREE 2 (nucleotides / nt|proteins / aa)")
PUBLIC_JOB = re.compile(r"(?:Public IQ-TREE / ([a-z]+) / )?Public trees / IQ-TREE 2 (nucleotides / nt|proteins / aa)")
PUBLIC_COPY = re.compile(r"candidate-paused-(public-([a-z]+)torquevirus(?:_20\d{2}\.\d+)?)-(nt|aa)-([1-9]\d*)")
CACHE = re.compile(r"scanellome-dual-v1-(nt|aa)-[0-9a-f]{64}-[0-9a-f]{64}-partial-([0-9]+)-([0-9]+)")


def api(path, method="GET"):
    # A lost response to a POST does not mean the rerun was rejected.
    delays = READ_DELAYS if method == "GET" else ()
    command = ["gh", "api", "--method", method, f"repos/{REPO}/actions/{path}"]
    for n in range(len(delays) + 1):
        try:
            data = subprocess.check_output(command, timeout=25, stderr=subprocess.PIPE)
            if method == "POST" and not data.strip():
                return {}
            return json.loads(data)
        except subprocess.CalledProcessError as exc:
            detail = (exc.stderr or b"").decode("utf-8", "replace")
            status = re.search(r"\bHTTP(?:/[\d.]+)?\s+(\d{3})\b", detail)
            reason = status[0] if status else "gh exit " + str(exc.returncode)
            temporary = (status[1] in {"408", "500", "502", "503", "504"} if status else
                         bool(re.search(r"timeout|timed out|connection reset|unexpected EOF", detail, re.I)))
            if not temporary:
                raise RuntimeError(f"{method} {path} failed ({reason}).") from exc
        except (subprocess.TimeoutExpired, json.JSONDecodeError) as exc:
            reason = type(exc).__name__
        if n == len(delays):
            raise RuntimeError(f"{method} {path} failed ({reason}) after {n + 1} request(s).")
        print(f"::warning::GET {path} failed ({reason}). Retrying in {delays[n]}s.", flush=True)
        time.sleep(delays[n])


def pages(endpoint, key):
    delimiter = "&" if "?" in endpoint else "?"
    # Job responses include all steps and can exceed GitHub's API time budget.
    size = JOB_PAGE_SIZE if key == "jobs" else 100
    seen = set()
    total = None
    for page in range(1, 5000 // size + 1):
        result = api(f"{endpoint}{delimiter}per_page={size}&page={page}")
        rows = result[key]
        if key == "jobs":
            if total is None:
                total = result["total_count"]
            if (total != result["total_count"] or len(rows) != min(size, total - len(seen))
                    or len({row["id"] for row in rows} - seen) != len(rows)):
                raise RuntimeError("Incomplete or changing job list. No retry requested.")
            seen.update(row["id"] for row in rows)
        yield from rows
        if page * size >= result["total_count"]:
            return
    raise RuntimeError("Too many results to establish retry eligibility")


def eligible(run, run_id, attempt):
    branch, events = WORKFLOWS.get(run["path"], (None, ()))
    return (
        run["id"] == run_id and run["run_attempt"] == attempt
        and run["status"] == "completed" and run["conclusion"] == "failure"
        and run["head_branch"] == branch
        and (run.get("head_repository") or {}).get("full_name") == REPO
        and run["event"] in events
        and 1 <= attempt <= MAX_RETRIES[branch]
    )


def paused(job, attempt, run):
    if (job["conclusion"] != "failure" or job.get("run_attempt") != attempt
            or [s["name"] for s in job.get("steps", ()) if s["conclusion"] == "failure"] != [PAUSE_STEP]):
        return None
    if run["path"] == MOLECULE:
        title = MOLECULE_TITLE.fullmatch(run.get("display_title", ""))
        job_name = MOLECULE_JOB.fullmatch(job["name"])
        if title and title[1] in PUBLIC_GENERA and job_name and job_name[1][-2:] == title[2]:
            return title[1], title[2]
        return None
    public = run["head_branch"] == "main"
    match = (PUBLIC_JOB if public else JOB).fullmatch(job["name"])
    if not match:
        return None
    unit = match[1]
    if public:
        # A manual run names its genus in the title. A release has one job prefix per genus.
        if run["event"] == "workflow_dispatch":
            title = PUBLIC_TITLE.fullmatch(run.get("display_title", ""))
            if unit or not title:
                return None
            unit = title[1]
        if unit not in PUBLIC_GENERA:
            return None
    return unit, match[2][-2:]


def parent_alignment(run, tag):
    """The two child runs share a specific artifact, independent of either retry counter."""
    alias, _, parent_id, artifact_id = MOLECULE_TITLE.fullmatch(run["display_title"]).groups()
    base = f"runs/{parent_id}"
    parent = api(base)
    if (parent["id"] != int(parent_id) or parent["head_branch"] != "main"
            or (parent.get("head_repository") or {}).get("full_name") != REPO):
        return False
    if parent["path"] == ".github/workflows/public-iq.yml":
        if parent["event"] != "workflow_dispatch" or parent["display_title"] != "Public IQ-TREE / " + alias:
            return False
    elif parent["path"] != ".github/workflows/prerelease-genus.yml" or parent["event"] != "push":
        return False
    for artifact in pages(f"{base}/artifacts", "artifacts"):
        if artifact["id"] == int(artifact_id):
            match = re.fullmatch(r"candidate-align-" + re.escape(tag) + r"-([1-9][0-9]*)", artifact["name"])
            return (not artifact["expired"] and artifact["size_in_bytes"] > 0
                    and bool(match) and int(match[1]) <= parent["run_attempt"])
    return False


def public_copies_match(copies, units, attempt, run):
    # Original runs carry their own shared alignment, sometimes from an earlier attempt.
    found, tags = set(), {}
    for name in copies:
        match = PUBLIC_COPY.fullmatch(name)
        if not match or match[4] != str(attempt):
            continue
        tag, alias, stage, _ = match.groups()
        if tags.setdefault(alias, tag) != tag or (alias, stage) in found:
            return False
        if run["path"] != MOLECULE and not any(
                f"candidate-align-{tag}-{n}" in copies for n in range(1, attempt + 1)):
            return False
        found.add((alias, stage))
    if found != set(units):
        return False
    return run["path"] != MOLECULE or parent_alignment(run, tags[units[0][0]])


def resume(run_id, expected_attempt=None, dry_run=True):
    base = f"runs/{run_id}"
    run = api(base)
    attempt = run["run_attempt"]
    if expected_attempt is not None and expected_attempt != attempt:
        return "Skipped a stale completion event."
    if not eligible(run, run_id, attempt):
        return "No retry. The run is ineligible or the retry limit was reached."

    # The failed-jobs API retries every failure. Never mix a pause with a real error.
    units = []
    for job in pages(f"{base}/jobs?filter=latest", "jobs"):
        if job["conclusion"] in ("success", "skipped"):
            continue
        unit = paused(job, attempt, run)
        if not unit:
            return "Manual review required. A failure was not an IQ-TREE time-budget pause."
        units.append(unit)
    if not units or len(units) != len(set(units)):
        return "No unambiguous paused jobs found."

    copies = {a["name"] for a in pages(f"{base}/artifacts", "artifacts")
              if not a["expired"] and a["size_in_bytes"] > 0}
    branch = run["head_branch"]
    limit = MAX_RETRIES[branch]
    if branch == "main":
        if not public_copies_match(copies, units, attempt, run):
            return "Manual review required. Public recovery artifacts or alignments do not match."
    elif any(f"candidate-paused-{unit}-{stage}-{attempt}" not in copies for unit, stage in units):
        return "Manual review required. A recovery artifact is missing."
    # Cache names carry the input digest, molecule, run and attempt, but not the unit name.
    endpoint = f"caches?ref=refs%2Fheads%2F{branch}&key=scanellome-dual-v1-"
    keys = {c["key"] for c in pages(endpoint, "actions_caches")
            if c["ref"] == f"refs/heads/{branch}" and c["size_in_bytes"] > 0}
    cached = Counter(m[1] for key in keys if (m := CACHE.fullmatch(key))
                     and (m[2], m[3]) == (str(run_id), str(attempt)))
    if cached != Counter(stage for _, stage in units):
        return "Manual review required. Partial caches do not match this attempt."

    if dry_run:
        return f"Dry run. {len(units)} paused IQ-TREE jobs eligible for retry {attempt}/{limit}."
    # A user may have started a manual retry while we inspected the artifacts.
    current = api(base)
    if not eligible(current, run_id, attempt) or any(
            current.get(key) != run.get(key) for key in ("head_sha", "head_branch", "path", "event", "display_title")):
        return "Skipped. The run changed during verification."
    api(f"{base}/rerun-failed-jobs", "POST")
    return f"Requested retry {attempt}/{limit} for {len(units)} paused jobs and their dependents."


if __name__ == "__main__":
    if os.environ.get("GITHUB_REF") != "refs/heads/main":
        raise SystemExit("Run this controller on main only.")
    raw = os.environ["TREE_RUN_ID"]
    if not re.fullmatch(r"[1-9][0-9]{0,18}", raw) or os.environ["GITHUB_REPOSITORY"] != REPO:
        raise SystemExit("Expected a numeric run ID in the SCANellome repository.")
    event_attempt = os.environ.get("TREE_ATTEMPT")
    if os.environ["GITHUB_EVENT_NAME"] == "workflow_run" and not event_attempt:
        raise SystemExit("Missing source attempt.")
    message = resume(int(raw), int(event_attempt) if event_attempt else None,
                     dry_run=os.environ.get("DRY_RUN", "true").lower() != "false")
    print(message)
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary:
        print(f"[IQ-TREE run {raw}](https://github.com/{REPO}/actions/runs/{raw}) - {message}", file=summary)
