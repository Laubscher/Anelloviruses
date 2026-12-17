"""Pass GitHub Actions inputs to the shared CLI."""

import os
from datetime import datetime
from pathlib import Path
import re
import sys
from scanellome_db.cli import main
from scanellome_db.config import select_genera


def parse_request(text):
    """Accept the legacy optional rcN/date suffix without treating it as a genus."""
    words = text.split()
    if len(words) < 2 or words[0] not in {"check", "collect", "download", "review", "update", "representatives"}:
        raise ValueError("Expected an action followed by one or more genera")
    if "at" in words:
        if words.count("at") != 1 or words[-2] != "at":
            raise ValueError("Expected a single trailing 'at <ISO timestamp>'")
        datetime.fromisoformat(words[-1].replace("Z", "+00:00"))
        words = words[:-2]
    if re.fullmatch(r"rc[1-9][0-9]*", words[-1]):
        words.pop()
    if len(words) < 2:
        raise ValueError("Select at least one genus")
    return {"collect": "download", "review": "update"}.get(words[0], words[0]), words[1:]


def run():
    env = os.environ
    mode, genera = env.get("REQUEST_MODE"), env.get("REQUEST_GENERA", "")
    if not mode:
        mode, request_genera = parse_request(Path(".github/requests/beta-gamma.txt").read_text())
        genera = " ".join(request_genera)
    selected = select_genera(
        genera.split(),
        include_unclassified=mode not in {"representatives", "tree", "tree-check", "global"},
    )
    if not selected:
        raise ValueError("Select at least one genus")
    threads = str(int(env.get("REQUEST_THREADS") or "4"))
    if int(threads) < 1:
        raise ValueError("Expected a positive thread count")
    version = env.get("REQUEST_VERSION", "")
    root = Path(env["RUNNER_TEMP"]) / "scanellome"
    common = ["--repo", str(Path.cwd())]

    def call(command):
        code = main(command + common)
        if code:
            raise SystemExit(code)

    if mode in {"update", "representatives"}:
        from scanellome_db.candidate_cycle import candidate_cycle
        from scanellome_db.candidate_actions import git, prepare_producer

        if env.get("REQUEST_PREVIOUS"):
            raise ValueError("Persistent candidates choose their current baseline; --previous is only supported by the standalone representatives command")
        base = git(Path.cwd(), "rev-parse", "HEAD").decode().strip()
        result = candidate_cycle(
            Path.cwd(), selected, root, version=version or None, threads=int(threads),
            email=env.get("NCBI_EMAIL", ""), refresh_only=mode == "representatives",
        )
        if result.get("reason") == "busy" or result.get("status") == "skipped" and not root.exists():
            print("Candidate processing skipped: another process is active")
            return
        prepare_producer(
            Path.cwd(), root, result, base_sha=base, origin_sha=env.get("GITHUB_SHA") or base,
            run_id=int(env.get("GITHUB_RUN_ID") or "0"),
            run_attempt=int(env.get("GITHUB_RUN_ATTEMPT") or "1"),
        )
        if env.get("GITHUB_OUTPUT"):
            with open(env["GITHUB_OUTPUT"], "a") as stream:
                stream.write("base_sha=" + base + "\npersist_ready=true\n")
        if result["status"] == "incomplete":
            print("::warning::Some genera need review; finalized candidates will be retained")
    elif mode in {"check", "download"}:
        root.mkdir()
        command = ["download", *selected, "--out", str(root / "input")]
        if mode == "check":
            command += ["--check"]
        call(command)
    elif mode == "global":
        root.mkdir()
        call(["global", "--out", str(root / "global"), "--version", version])
    elif mode in {"tree", "tree-check"}:
        root.mkdir()
        failed = []
        for genus in selected:
            command = [
                "tree",
                genus,
                "--version",
                version,
                "--out",
                str(root / (genus + ".json")),
                "--threads",
                threads,
            ]
            if mode == "tree-check":
                command.append("--check")
            if main(command + common):
                failed.append(genus)
        if failed:
            raise RuntimeError(
                "Tree inputs or construction need review: " + ", ".join(failed)
            )
    else:
        raise ValueError("Unknown mode - " + mode)
    with open(env["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as summary:
        summary.write("Persistent candidate processing prepared for commit.\n\n" if mode in {"update", "representatives"}
                      else "Results saved as an artifact. No database changes or publication.\n\n")
        if mode in {"update", "representatives"} and result["status"] == "incomplete":
            summary.write("**Some genera are incomplete. Successful finalized data are retained; inspect cycle.json.**\n\n")
        for path in root.rglob("summary.tsv"):
            summary.write(
                str(path.relative_to(root))
                + "\n\n```text\n"
                + path.read_text()
                + "```\n\n"
            )


if __name__ == "__main__":
    run()
