"""Apply queued candidate annotations and prepare their persistence artifact."""

import os
from pathlib import Path

from scanellome_db.candidate_actions import git, prepare_producer
from scanellome_db.candidate_annotations import apply_requests
from scanellome_db.config import select_genera


def run():
    env = os.environ
    requested = env.get("REQUEST_GENERA", "").split()
    genera = select_genera(requested, include_unclassified=False) if requested else None
    if requested and not genera:
        raise ValueError("Select at least one named genus")
    root = Path(env["RUNNER_TEMP"]) / "scanellome"
    repo = Path.cwd()
    base = git(repo, "rev-parse", "HEAD").decode().strip()
    result = apply_requests(repo, root, genera=genera)
    if result.get("reason") == "busy":
        raise RuntimeError("Candidate state is locked; retry the saved annotation requests")
    root.mkdir(parents=True, exist_ok=True)
    prepare_producer(
        repo, root, result, base_sha=base, origin_sha=env.get("GITHUB_SHA") or base,
        run_id=int(env.get("GITHUB_RUN_ID") or "0"),
        run_attempt=int(env.get("GITHUB_RUN_ATTEMPT") or "1"),
    )
    if env.get("GITHUB_OUTPUT"):
        with open(env["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
            stream.write("base_sha=" + base + "\npersist_ready=true\n")
    if env.get("GITHUB_STEP_SUMMARY"):
        with open(env["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
            stream.write("Candidate annotations: " + result["status"] + ".\n\n")
            stream.write("Accepted metadata and request receipts are prepared for commit. Published FASTA files are unchanged.\n")
            if result["status"] == "incomplete":
                stream.write("\nSome requests need review. Valid changes and rejection receipts are retained; inspect the annotation reports.\n")
    return result


if __name__ == "__main__":
    run()
