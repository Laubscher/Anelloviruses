"""Pass GitHub Actions inputs to the shared CLI."""

from collections import Counter
import csv
import os
import json
from datetime import datetime
from pathlib import Path
import re
import sys
from scanellome_db.candidate_actions import METADATA_ERROR, REVIEW_REQUESTS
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


CURATION = REVIEW_REQUESTS | {"revise_start", "correct_orf1", "withdraw", "restore", "rescreen", "exclude", "release"}


def pushed_request(env):
    from scanellome_db.candidate_actions import checked_request, pushed_input

    path, data = pushed_input(env)
    if path is None:
        mode, genera = parse_request(data.decode())
        return mode, " ".join(genera), None
    request = json.loads(data)
    action, genus = request["action"], path.parent.name
    fields = {"schema", "action", "request_id", "genus", "expected_state_sha256"}
    if action == "revise_start":
        from scanellome_db.start_revision import requested_starts
        requested_starts(request)
        fields |= {"revisions"} if "revisions" in request else {"accessions", "start_nt", "sequence_sha256"}
    elif action in REVIEW_REQUESTS:
        from scanellome_db.review_edit_authority import review_fields
        fields |= review_fields(request)
    elif action == "correct_orf1":
        from scanellome_db.review_edit import validate_correction
        validate_correction(request)
        fields |= {"review_id", "sequence_sha256", "sequence", "note"}
        if "host" in request:
            fields.add("host")
    elif "review_ids" in request:
        from scanellome_db.review_removal import validate_review_ids
        validate_review_ids(request)
        fields |= {"review_ids", "species"}
    else:
        fields |= {"accessions"} if action in {"withdraw", "restore"} else {"review_id", "species"}
        if action == "release" and request.get("monitor") is True:
            fields.add("monitor")
    if (set(request) != fields or request["schema"] != "scanellome-candidate-curation-request-v1"
            or action not in CURATION or request["request_id"] != path.stem or request["genus"] != genus
            or not isinstance(request["expected_state_sha256"], str)
            or not re.fullmatch("[0-9a-f]{64}", request["expected_state_sha256"])):
        raise ValueError("Invalid candidate review request")
    if action in {"recheck", "release"}:
        request = checked_request(request, path, env["GITHUB_SHA"])
    return action, genus, request


def survey_summary(root):
    path = root / "input/snapshot.json"
    if not path.is_file():
        return ""
    snapshot = json.loads(path.read_bytes())
    if not snapshot.get("family_survey"):
        return ""
    lines = []
    if "family_counts" in snapshot:
        pending = int(snapshot["family_counts"].get("PENDING", 0))
        lines.append(f"Family survey - {pending} pending. See `input/family_survey.tsv`.")
    if "external_genera" in snapshot:
        external = snapshot["external_genera"]
        lines.append(f"Outside the catalogue - {external['exported']} CDS in {external['genera']} genus FASTAs, "
                     f"{external['held']} held. See `input/external_genera/`.")
    if "mirror" in snapshot:
        data = snapshot["mirror"]["pending_scopes"]
        lines.append(f"Taxonomy audit of pending records - {int(data.get('catalogue', 0))} catalogue, "
                     f"{int(data.get('external', 0))} external, {int(data.get('unresolved', 0))} unresolved. "
                     f"See input/mirror/index.html and review.tsv in the screened archive. "
                     f"{int(snapshot['mirror']['review'])} flagged across the full audit.")
    if "history_only_counts" in snapshot:
        counts = snapshot["history_only_counts"]
        lines.append(f"History only - {int(counts['total'])} recorded, {int(counts['matched'])} found in searches, "
                     f"{int(counts['in_reference_files'])} in reference files. See `input/history_only.tsv`.")
    return "".join("\n\n" + line for line in lines)


def guide_summary(review):
    path = review / "reports/group_preclassification.tsv"
    if not path.is_file():
        return ""
    with path.open(newline="") as stream:
        counts = Counter(row["method"] for row in csv.DictReader(stream, delimiter="\t"))
    guided = counts.pop("patristic_distance", 0)
    fallback = sum(counts.values())
    text = f"\n\nGroup searches - {guided} ordered by IQ-TREE, {fallback} with the standard search order."
    if fallback:
        reasons = ", ".join(f"{key} ({n})" for key, n in sorted(counts.items()) if re.fullmatch("[a-z_]+", key))
        text += f" Reasons - {reasons}."
    return text + " See `reports/group_preclassification.tsv` in the review directory."


def checkpoint_summary(root, env, status, selected, base):
    path = env.get("GITHUB_STEP_SUMMARY")
    if not path:
        return
    try:
        if status == "screened":
            info = json.loads((root / "screened/screen.json").read_bytes())
            details = f"Records to classify — {len(info['passing'])}." + survey_summary(root)
        else:
            plan = json.loads((root / "cycle-plan.json").read_bytes())
            review = root / plan.get("review_directory", "review")
            info = json.loads((review / "run.json").read_bytes())
            details = f"Proposed additions — {int(info['candidates'])}. Awaiting the candidate commit." + guide_summary(review)
            if info.get("outside_group_skips"):
                details += f" Out-of-group alignments ruled out below the threshold - {int(info['outside_group_skips']):,}."
        with open(path, "a", encoding="utf-8") as stream:
            stream.write(f"### Checkpoint ready / {status} / {', '.join(selected)} / {base[:12]}\n\n{details}\n")
    except (OSError, KeyError, ValueError, TypeError, AttributeError):
        print("Unable to summarize the checkpoint", file=sys.stderr)


def failure_summary(error):
    env = os.environ
    path = env.get("GITHUB_STEP_SUMMARY")
    if not path:
        return
    job = {"prepare": "database", "classify": "classification", "assemble": "representatives"}.get(
        env.get("UPDATE_STAGE"), "database")
    message = str(error)
    reason = {
        "Mismatch between multiple assignments and held records":
            "The current classification report and the multiple-species review list disagree.",
        "Checkpoint files are incomplete or have changed":
            "Some files in the saved checkpoint changed or are missing.",
        "Checkpoint belongs to a different request or revision":
            "The checkpoint does not belong to this request and revision.",
        "Missing or changed checkpoint manifest":
            "The checkpoint manifest is missing or has changed.",
        "No requested candidate could be finalized. Review cycle.json before retrying.":
            "No candidate was finalized. See cycle.json in the diagnostics.",
        "Candidate processing was blocked by an active local process.":
            "The runner was busy. No candidate was committed. Start a new run when the runner is free.",
        "Processing baseline changed":
            "The dev branch changed after the checkpoint was created. Start a new update.",
        "Reference data changed since the first job":
            "An input changed after screening. Check the reference decisions and other inputs before starting a new update.",
        METADATA_ERROR: METADATA_ERROR,
        "Candidate changed. Reload the candidate tree.":
            "Reload Review or the candidate tree and submit a new request.",
    }.get(message, "Check the failed step in the job log.")
    lines = [f"### {job.capitalize()} failed", "", reason, ""]
    if env.get("REQUEST_MODE") == "update" or job != "database":
        if job != "database" and "checkpoint" not in message.lower() and message not in {
            "Processing baseline changed", "Mismatch between multiple assignments and held records",
            "Reference data changed since the first job", METADATA_ERROR,
        }:
            stage = "screened" if job == "classification" else "classified"
            lines.append(f"For a temporary failure on unchanged dev, use **Re-run failed jobs** to reuse the {stage} checkpoint if available.")
        lines.append("After a code or data change, use **Run workflow** on dev for a new update.")
    run_id, attempt = env.get("GITHUB_RUN_ID", ""), env.get("GITHUB_RUN_ATTEMPT", "")
    if run_id.isdecimal() and attempt.isdecimal():
        lines.extend(["", f"Diagnostics artifact (if uploaded) — `scanellome-diagnostics-{job}-{run_id}-{attempt}`."])
    with open(path, "a", encoding="utf-8") as stream:
        stream.write("\n".join(lines) + "\n")


def run():
    try:
        return _run()
    except (Exception, SystemExit) as exc:
        if not isinstance(exc, SystemExit) or exc.code:
            try:
                failure_summary(exc)
            except OSError:
                print("Unable to write the job summary", file=sys.stderr)
        raise


def _run():
    env = os.environ
    mode, genera = env.get("REQUEST_MODE"), env.get("REQUEST_GENERA", "")
    resolution = None
    if not mode:
        mode, genera, resolution = pushed_request(env)
    if mode in CURATION:
        if resolution is None:
            if mode in REVIEW_REQUESTS:
                raise ValueError("Submit this decision from the current candidate review")
            if mode == "correct_orf1":
                raise ValueError("Submit a correction from the current candidate review")
            if mode == "revise_start":
                raise ValueError("Submit a start revision from a current candidate tree")
            resolution = dict(action=mode)
            chosen = env.get("REQUEST_RECORDS", "").strip()
            if mode in {"withdraw", "restore"}:
                resolution["accessions"] = chosen.replace(",", " ").split()
                if mode == "withdraw":
                    resolution["reason"] = env.get("WITHDRAWAL_REASON") or "manual_withdrawal"
            else:
                resolution.update(review_id=chosen, species=env.get("REQUEST_SPECIES", "").strip())
        resolution.update(actor=env["GITHUB_ACTOR"], origin=env["GITHUB_SHA"], run_id=env["GITHUB_RUN_ID"])
    elif env.get("REQUEST_RECORDS") or env.get("REQUEST_SPECIES"):
        raise ValueError("Only a review action accepts records or a target species")
    stage = env.get("UPDATE_STAGE") or None
    if stage and stage not in {"prepare", "classify", "assemble"}:
        raise ValueError("Unknown update job")
    if mode != "update":
        if stage in {"classify", "assemble"}:
            raise ValueError("Only updates can resume from a checkpoint")
        stage = None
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

    if mode in {"update", "representatives"} | CURATION:
        from scanellome_db.candidate_cycle import candidate_cycle
        from scanellome_db.candidate_actions import git, prepare_producer

        if env.get("REQUEST_PREVIOUS"):
            raise ValueError("Persistent candidates choose their current baseline; --previous is only supported by the standalone representatives command")
        base = git(Path.cwd(), "rev-parse", "HEAD").decode().strip()
        if stage in {"classify", "assemble"}:
            from scanellome_db.job_checkpoint import restore
            from scanellome_db.candidate_actions import require_request_changes

            if env.get("GITHUB_ACTIONS") == "true":
                tip = git(Path.cwd(), "for-each-ref", "--format=%(objectname)",
                          "refs/remotes/origin/dev").decode().strip()
                try:
                    if tip:
                        require_request_changes(Path.cwd(), base, tip)
                except (ValueError, RuntimeError) as exc:
                    raise ValueError("Processing baseline changed") from exc
            restore(root, env, base, "screened" if stage == "classify" else "classified",
                    selected, version, threads)
        result = candidate_cycle(
            Path.cwd(), selected, root, version=version or None, threads=int(threads),
            email=env.get("NCBI_EMAIL", ""), refresh_only=mode != "update", resolution=resolution,
            ci_stage=stage,
        )
        if result.get("reason") == "busy" or result.get("status") == "skipped" and not root.exists():
            if resolution is not None:
                raise RuntimeError("Review request not applied. Wait for the current run to finish and reload the candidate.")
            raise RuntimeError("Candidate processing was blocked by an active local process.")
        if stage in {"prepare", "classify"}:
            from scanellome_db.job_checkpoint import save
            status = "screened" if stage == "prepare" else "classified"
            if result["status"] != status:
                raise ValueError("Incomplete processing step")
            checksum = save(root, env, base, status, selected, version, threads)
            with open(env["GITHUB_OUTPUT"], "a") as stream:
                stream.write(f"base_sha={base}\ncheckpoint={status}\ncheckpoint_sha256={checksum}\n")
            checkpoint_summary(root, env, status, selected, base)
            return
        if result["status"] == "incomplete" and not any(
            r.get("status") == "ready" for r in result["exports"]
        ):
            print(json.dumps(result["exports"], indent=2), flush=True)
            raise RuntimeError("No requested candidate could be finalized. Review cycle.json before retrying.")
        prepare_producer(
            Path.cwd(), root, result, base_sha=base, origin_sha=env.get("GITHUB_SHA") or base,
            run_id=int(env.get("GITHUB_RUN_ID") or "0"),
            run_attempt=int(env.get("GITHUB_RUN_ATTEMPT") or "1"),
            identity_mode=mode, run_context=env if env.get("GITHUB_ACTIONS") == "true" else None,
        )
        if env.get("GITHUB_OUTPUT"):
            with open(env["GITHUB_OUTPUT"], "a") as stream:
                stream.write("base_sha=" + base + "\npersist_ready=true\n")
        if result["status"] == "incomplete":
            print("::warning::Some genera need review; finalized candidates will be retained")
    elif mode in {"check", "download"}:
        root.mkdir()
        command = ["download", *selected, "--out", str(root / "input")]
        from scanellome_db.candidate_cycle import expanded_update
        from scanellome_db.repository import Repository
        if expanded_update(Repository(Path.cwd()), selected, version):
            command += ["--family-survey"]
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
        summary.write("Persistent candidate processing prepared for commit.\n\n" if mode in {"update", "representatives"} | CURATION
                      else "Results saved as an artifact. No database changes or publication.\n\n")
        if mode in {"update", "representatives"} and result["status"] == "incomplete":
            summary.write("**Some genera are incomplete. Successful finalized data are retained; inspect cycle.json.**\n\n")
        if mode == "update" and "genus_review" in result:
            n = len(result["genus_review"]["projected"])
            summary.write(f"Genus preclassification - {n} provisional tree placements for review. "
                          "No species assigned by this step. See `genus_preclassification/placements.tsv`.\n\n")
        if mode in {"check", "download"}:
            summary.write(survey_summary(root) + "\n\n")
        for table in sorted((root / "representatives").glob("*/identities/summary.json")):
            pairs = json.loads(table.read_bytes())
            summary.write(f"### Pairwise nucleotide identities - {table.parents[1].name}\n\n"
                          f"{pairs['pair_count']:,} stored pairs. {pairs['member_archive_hits']:,} "
                          "comparisons reused from dev for member assignment. "
                          "See `" + table.parent.relative_to(root).as_posix()
                          + "/index.html` and the TSV files in the database artifact. "
                          f"Report parts - {pairs['report_parts']}.\n\n")
        for table in root.rglob("3seq-review.tsv"):
            summary.write("### 3SEQ - manual review required\n\n```text\n" + table.read_text()[:64000] + "```\n\n")
        for path in root.rglob("summary.tsv"):
            summary.write(
                str(path.relative_to(root))
                + "\n\n```text\n"
                + path.read_text()
                + "```\n\n"
            )


if __name__ == "__main__":
    run()
