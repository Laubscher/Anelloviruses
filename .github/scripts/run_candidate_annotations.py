"""Apply queued candidate annotations and prepare their persistence artifact."""

from collections import Counter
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
    counts = Counter(row["status"] for row in result.get("requests", []))
    totals = ", ".join(f"{counts[key]} {key}" for key in ("applied", "rejected", "failed", "skipped"))
    needs_review = result["status"] == "incomplete" or counts["rejected"] + counts["failed"] > 0
    if env.get("GITHUB_STEP_SUMMARY"):
        with open(env["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
            stream.write(f"### Candidate annotations\n\n{totals}.\n\n")
            for row in result.get("requests", []):
                change = row.get("swap")
                if change:
                    added = ", ".join(change["additional"]) or "none"
                    stream.write(
                        f'#### {row["genus"]} - {change["old"]} → {change["new"]}\n\n'
                        f'All {change["checked"]} cluster members have a direct link at or above 91% NT. '
                        f'{change["redirected"]} moved to other existing representatives.\n\n'
                        f'Additional representatives - {added}. '
                        f'The candidate FASTA now contains {change["representatives"]} representatives.\n\n'
                    )
            if needs_review:
                stream.write("Inspect cycle.json for the requests that need review.\n\n")
    if counts["failed"] and not result["exports"] and not result["changed_files"]:
        raise RuntimeError("No annotation request could be finalized. Inspect cycle.json before retrying.")
    root.mkdir(parents=True, exist_ok=True)
    prepare_producer(
        repo, root, result, base_sha=base, origin_sha=env.get("GITHUB_SHA") or base,
        run_id=int(env.get("GITHUB_RUN_ID") or "0"),
        run_attempt=int(env.get("GITHUB_RUN_ATTEMPT") or "1"),
    )
    if env.get("GITHUB_OUTPUT"):
        with open(env["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
            stream.write("base_sha=" + base + "\npersist_ready=true\n")
    if result["changed_files"] and env.get("GITHUB_STEP_SUMMARY"):
        with open(env["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as stream:
            stream.write("Valid changes and rejection receipts are prepared for commit. Published FASTA files are unchanged.\n")
    if needs_review:
        print(f"::warning::Candidate annotation requests need review. {totals}. Inspect cycle.json.")
    return result


if __name__ == "__main__":
    run()
