"""Bind a completed public NT or AA artifact to its original alignment and tagged input."""
import argparse
import json
import os
from pathlib import Path
import re

from . import public_jobs
from .config import GENERA, PRERELEASE_GENERA
from .publication import GitHub, Publisher

REPO = "Laubscher/Anelloviruses"
PARENT = ".github/workflows/public-iq.yml"
RELEASE = ".github/workflows/prerelease-genus.yml"
CHILD = ".github/workflows/public-molecule.yml"
LABELS = {"nt": "nucleotides", "aa": "proteins"}


def number(value):
    if not re.fullmatch("[1-9][0-9]{0,18}", str(value)):
        raise ValueError("Expected a positive run or artifact ID")
    return int(value)


def get_run(api, run_id):
    run = api.request(f"/actions/runs/{number(run_id)}")
    if (run["id"] != number(run_id) or run["head_branch"] != "main"
            or (run.get("head_repository") or {}).get("full_name") != REPO
            or run["conclusion"] in {"cancelled", "skipped"}):
        raise ValueError("Not a public main run in this repository")
    return run


def check_parent(run, genus, *, manual_only=False):
    if GENERA.get(genus) not in PRERELEASE_GENERA:
        raise ValueError("Unsupported public genus")
    if (run["path"] == PARENT and run["event"] == "workflow_dispatch"
            and run["display_title"] == "Public IQ-TREE / " + genus):
        return
    if not manual_only and run["path"] == RELEASE and run["event"] == "push":
        return
    raise ValueError("Wrong public workflow, event or genus")


def rows(api, run, field):
    query = "filter=latest&" if field == "jobs" else ""
    for page in range(1, 51):
        result = api.request(f"/actions/runs/{run['id']}/{field}?{query}per_page=100&page={page}")
        yield from result[field]
        if page * 100 >= result["total_count"]:
            return
    raise ValueError("Unexpectedly large public workflow")


def available(artifact):
    return not artifact["expired"] and artifact["size_in_bytes"] > 0


def check_artifact(api, run, artifact_id, stage, unit):
    key = number(artifact_id)
    artifact = api.request(f"/actions/artifacts/{key}")
    origin = artifact["workflow_run"]
    match = re.fullmatch(f"candidate-{stage}-" + re.escape(unit) + r"-([1-9][0-9]*)", artifact["name"])
    if (not match or int(match[1]) > run["run_attempt"] or not available(artifact)
            or artifact["id"] != key or origin["id"] != run["id"] or origin["head_branch"] != "main"
            or origin["head_sha"] != run["head_sha"]
            or origin["head_repository_id"] != origin["repository_id"]):
        raise ValueError("Wrong, expired or empty public " + stage + " artifact")


def verify(api, unit, env, *, result=False):
    genus, molecule = env["GENUS"], env["MOLECULE"]
    if molecule not in LABELS:
        raise ValueError("Expected nt or aa")
    parent = get_run(api, env["PARENT"])
    check_parent(parent, genus)
    check_artifact(api, parent, env["ALIGNMENT"], "align", unit)
    if not result:
        return
    origin = get_run(api, env["RESULT_RUN"])
    if origin["id"] == parent["id"]:
        check_parent(parent, genus, manual_only=True)
    else:
        expected = f"Public IQ-TREE / {genus} / {molecule} / {parent['id']} / {env['ALIGNMENT']}"
        if (origin["path"] != CHILD or origin["event"] != "workflow_dispatch"
                or origin["display_title"] != expected):
            raise ValueError("Tree and alignment have different producers")
    check_artifact(api, origin, env["RESULT"], molecule, unit)


def legacy_stages(api, run):
    """Read previous combined runs, including a successful job retained across retries."""
    genus = run["display_title"].removeprefix("Public IQ-TREE / ")
    check_parent(run, genus, manual_only=True)
    complete = {job["name"] for job in rows(api, run, "jobs") if job["conclusion"] == "success"}
    result = {}
    pattern = re.compile(r"candidate-(align|nt|aa)-(public-" + GENERA[genus].lower()
                         + r"(?:_20[0-9]{2}\.[0-9]+)?)-([1-9][0-9]*)")
    for entry in rows(api, run, "artifacts"):
        match = pattern.fullmatch(entry["name"])
        if match and available(entry) and int(match[3]) <= run["run_attempt"]:
            result.setdefault(match[1], []).append((match[2], str(number(entry["id"]))))
    alignments = result.get("align", [])
    if len(alignments) != 1 or "Public trees / Shared MAFFT / align" not in complete:
        return []
    unit, alignment = alignments[0]
    stages = []
    for molecule, label in LABELS.items():
        if f"Public trees / IQ-TREE 2 {label} / {molecule}" not in complete:
            continue
        trees = result.get(molecule, [])
        if len(trees) == 1 and trees[0][0] == unit:
            stages.append(dict(genus=genus, molecule=molecule, parent=str(run["id"]),
                               alignment=alignment, result=trees[0][1]))
    # If both jobs have finished, the original workflow publishes the complete pair.
    return stages if len(stages) == 1 else []


def discover(api, run_id):
    if run_id:
        return legacy_stages(api, get_run(api, run_id))
    # On installation only inspect already active public calculations. Never start a tree.
    runs = api.request("/actions/workflows/public-iq.yml/runs?branch=main&event=workflow_dispatch&per_page=100")
    stages = []
    for run in runs["workflow_runs"]:
        if run["status"] in {"in_progress", "queued", "waiting", "requested", "pending"}:
            stages.extend(legacy_stages(api, get_run(api, run["id"])))
    return stages


def output(**values):
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
        for key, value in values.items():
            print(f"{key}={value}", file=stream)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=["discover", "verify", "check", "publish"])
    action = cli.parse_args().action
    env = os.environ
    if env["GITHUB_REPOSITORY"] != REPO or env["GITHUB_REF"] != "refs/heads/main":
        raise ValueError("Publication requires main on " + REPO)
    api = GitHub(REPO, env["GH_TOKEN"])
    if action == "discover":
        output(stages=json.dumps(discover(api, env.get("TREE_RUN_ID")), separators=(",", ":")))
        return
    service = Publisher(Path.cwd())
    service.require_main()
    item = public_jobs.release(service, env["GENUS"])
    verify(api, "public-" + item["tag"].lower(), env, result=action != "verify")
    if action == "check":
        return
    with public_jobs.snapshot(service, item) as source:
        if action == "verify":
            data, _, _ = public_jobs.read_genus(source, item["genus"], item["rep_version"])
            unit = public_jobs.unit_for(item, data)
            output(unit=unit["unit"], digest=unit["digest"])
            return
        from .visualization.single_page import publish_single
        publish_single(Path(env["RUNNER_TEMP"]) / "public-stage", item, source, service, api, env["MOLECULE"],
                       batch=number(env["ALIGNMENT"]) if env["PARENT"] != env["RESULT_RUN"] else None)


if __name__ == "__main__":
    main()
