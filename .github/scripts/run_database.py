"""Pass GitHub Actions inputs to the shared CLI."""

import os
from pathlib import Path
import sys
from scanellome_db.cli import main
from scanellome_db.config import select_genera


def run():
    env = os.environ
    mode, genera = env.get("REQUEST_MODE"), env.get("REQUEST_GENERA", "")
    if not mode:
        request = Path(".github/requests/beta-gamma.txt").read_text().split()
        if len(request) < 2 or request[0] not in {
            "check",
            "collect",
            "download",
            "review",
            "update",
        }:
            raise ValueError("Expected an action followed by one or more genera")
        mode = {"collect": "download", "review": "update"}.get(request[0], request[0])
        genera = " ".join(request[1:])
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
    root.mkdir()
    common = ["--repo", str(Path.cwd())]

    def call(command):
        code = main(command + common)
        if code:
            raise SystemExit(code)

    if mode in {"check", "download", "update"}:
        command = ["download", *selected, "--out", str(root / "input")]
        if mode == "check":
            command += ["--check"]
        call(command)
        if mode == "update":
            call(
                [
                    "update",
                    "--input",
                    str(root / "input"),
                    "--out",
                    str(root / "review"),
                    "--threads",
                    threads,
                ]
            )
    elif mode == "representatives":
        command = [
            "representatives",
            *selected,
            "--out",
            str(root / "representatives"),
            "--version",
            version,
            "--threads",
            threads,
        ]
        if env.get("REQUEST_PREVIOUS"):
            command += ["--previous", env["REQUEST_PREVIOUS"]]
        call(command)
    elif mode == "global":
        call(["global", "--out", str(root / "global"), "--version", version])
    elif mode in {"tree", "tree-check"}:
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
        summary.write(
            "Results saved as an artifact. No database changes or publication.\n\n"
        )
        for path in root.rglob("summary.tsv"):
            summary.write(
                str(path.relative_to(root))
                + "\n\n```text\n"
                + path.read_text()
                + "```\n\n"
            )


if __name__ == "__main__":
    run()
