"""Publish individual genus prereleases from the promoted main branch."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request

from .config import PRERELEASE_GENERA
from .core import DNA, accession as canonical_accession
from .metadata import fields, version
from .mirror_catalog import require_publishable

BRANCH = "db_Anellovirus"
PAGES_BRANCH = "gh-pages"
NAME = re.compile("FASTA/([A-Z][A-Za-z]+)_(20\\d{2}\\.\\d+)\\.fasta\\Z")


def historical_version(label):
    """Sort existing YYYY.0 releases without allowing new zero-numbered releases."""
    if re.fullmatch(r"20[0-9]{2}\.0", label):
        return int(label[:4]), 0, float("inf")
    return version(label)


def run(*args, cwd=None):
    result = subprocess.run(args, cwd=cwd, capture_output=True, check=False)
    if result.returncode:
        raise RuntimeError(result.stderr.decode(errors="replace").strip())
    return result.stdout


def read_fasta(data, genus, strict=True):
    records = {}
    seen = set()
    accession = None
    sequence = []
    metadata = {}

    def finish():
        if accession is None:
            return
        seq = "".join(sequence).upper()
        if not seq or not DNA.issuperset(seq):
            raise ValueError(f"Empty sequence or invalid alphabet for {accession}")
        records[accession] = (seq, metadata.copy())

    for line in data.decode("utf-8").splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            finish()
            accession = line[1:].partition(",")[0]
            if not re.fullmatch("[A-Za-z0-9_]+(?:\\.\\d+)?", accession):
                raise ValueError(f"Invalid accession - {accession}")
            key = canonical_accession(accession) if strict else accession
            if key in seen:
                raise ValueError(f"Duplicate accession - {accession}")
            seen.add(key)
            metadata = fields(line[1:], strict=strict)
            if metadata.get("GENUS") != genus:
                raise ValueError(f"GENUS does not match the filename for {accession}")
            sequence = []
        else:
            if accession is None:
                raise ValueError("Sequence data before the first FASTA header")
            sequence.append(line)
    finish()
    if not records:
        raise ValueError("Empty FASTA file")
    require_publishable(records)
    return records


class GitHub:
    def __init__(self, repository, token):
        self.repository = repository
        self.token = token
        self.base = f"https://api.github.com/repos/{repository}"

    def request(self, path, method="GET", payload=None, missing=False):
        headers = {
            "Authorization": f"Bearer {self.token}",
            "Accept": "application/vnd.github+json",
            "X-GitHub-Api-Version": "2026-03-10",
            "User-Agent": "SCANellome-prereleases",
        }
        data = None
        if payload is not None:
            data = json.dumps(payload).encode()
            headers["Content-Type"] = "application/json"
        request = urllib.request.Request(
            self.base + path, data=data, headers=headers, method=method
        )
        try:
            with urllib.request.urlopen(request, timeout=90) as response:
                return json.load(response)
        except urllib.error.HTTPError as error:
            if missing and error.code == 404:
                return None
            raise RuntimeError(f"GitHub API returned HTTP {error.code} for {path}") from error

    def get_release(self, tag):
        release = self.request(
            "/releases/tags/" + urllib.parse.quote(tag, safe=""), missing=True
        )
        if release:
            return release
        page = 1
        while True:
            releases = self.request(f"/releases?per_page=100&page={page}")
            for release in releases:
                if release["tag_name"] == tag:
                    return release
            if len(releases) < 100:
                return None
            page += 1

    def create_release(self, item, notes):
        return self.request(
            "/releases",
            "POST",
            {
                "tag_name": item["tag"],
                "target_commitish": BRANCH,
                "name": item["tag"],
                "body": notes,
                "draft": True,
                "prerelease": True,
                "make_latest": "false",
            },
        )

    def upload(self, release, item):
        with tempfile.TemporaryDirectory(prefix="scanellome-asset-") as temporary:
            path = Path(temporary) / Path(item["path"]).name
            path.write_bytes(item["data"])
            run(
                "gh",
                "release",
                "upload",
                item["tag"],
                str(path),
                "--repo",
                self.repository,
            )

    def verify_asset(self, release, item):
        name = Path(item["path"]).name
        assets = [asset for asset in release["assets"] if asset["name"] == name]
        if not assets:
            return False
        if len(assets) != 1 or assets[0]["state"] != "uploaded":
            raise ValueError(f"Incomplete or duplicate release asset - {name}")
        asset = assets[0]
        expected = "sha256:" + hashlib.sha256(item["data"]).hexdigest()
        if asset.get("digest"):
            matches = asset["digest"] == expected
        else:
            with tempfile.TemporaryDirectory(prefix="scanellome-verify-") as temporary:
                run(
                    "gh",
                    "release",
                    "download",
                    item["tag"],
                    "--repo",
                    self.repository,
                    "--pattern",
                    name,
                    "--dir",
                    temporary,
                )
                matches = (Path(temporary) / name).read_bytes() == item["data"]
        if not matches or asset["size"] != len(item["data"]):
            raise ValueError(f"Release asset differs from the source FASTA - {name}")
        return True

    def publish(self, release):
        return self.request(
            f"/releases/{release['id']}",
            "PATCH",
            {"draft": False, "prerelease": True, "make_latest": "false"},
        )


def refresh_primates(content, api):
    """Keep the static Primates link current for visitors without API access."""
    if "/releases/tag/Anellovirus_" not in content:
        return content
    try:
        latest = api.request("/releases/latest", missing=True)
    except (OSError, RuntimeError, ValueError) as error:
        print(f"::warning::Keeping the existing Primates link. {error}")
        return content
    if not isinstance(latest, dict) or latest.get("draft") is not False or latest.get("prerelease") is not False:
        return content
    tag = latest.get("tag_name")
    match = isinstance(tag, str) and re.fullmatch(r"Anellovirus_(20[0-9]{2}\.[1-9][0-9]*)", tag)
    if not match:
        return content
    return update_index(content, [dict(genus="Anellovirus", version=match[1], tag=tag)])


def update_index(content, items):
    for item in items:
        genus = re.escape(item["genus"])
        pattern = re.compile(
            f"""(?P<start><a\\b[^>]*?\\bhref=["\\'])https://github\\.com/Laubscher/Anelloviruses/releases/tag/(?P<old>{genus}(?:_20\\d{{2}}\\.\\d+)?)(?P<end>["\\'][^>]*>)(?P<label>[^<]*)(?P<close></a>)""",
            re.IGNORECASE,
        )
        matches = list(pattern.finditer(content))
        if not matches:
            print(
                f"::warning::No existing link for {item['genus']} in gh-pages/index.html."
            )
            continue
        if len(matches) != 1:
            raise ValueError(
                f"Multiple download links for {item['genus']} in index.html"
            )
        match = matches[0]
        old = match["old"]
        old_version = old.removeprefix(item["genus"] + "_")
        if old_version != old and historical_version(old_version) > version(item["version"]):
            continue
        # A legacy tag can have a versioned display title. Replace the entire title.
        title = match["label"].strip()
        if old == item["genus"] and re.fullmatch(genus + r"_20[0-9]{2}[.][0-9]+", title):
            old = title
        if match["label"].count(old) != 1:
            raise ValueError(
                f"Unexpected link text for {item['genus']} in index.html"
            )
        replacement = (
            match["start"]
            + "https://github.com/Laubscher/Anelloviruses/releases/tag/"
            + item["tag"]
            + match["end"]
            + match["label"].replace(old, item["tag"])
            + match["close"]
        )
        content = content[: match.start()] + replacement + content[match.end() :]
    return content


def confirm_pages(expected, api, settings):
    # A branch push may already have scheduled Pages. Avoid creating a second
    # deployment while the first is queued, and allow a cancelled build to be replaced.
    matching = requested = False
    failures = 0
    for attempt in range(60):
        build = api.request("/pages/builds/latest", missing=True)
        if build and build.get("commit") == expected:
            matching = True
            if build.get("status") == "built":
                print("Index published on GitHub Pages at " + settings.get("html_url", ""))
                return
            failures = failures + 1 if build.get("status") == "errored" else 0
            if failures >= 4:
                raise RuntimeError("GitHub Pages deployment failed - " + str(build.get("error")))
        elif attempt >= 3 and not matching and not requested:
            api.request("/pages/builds", "POST")
            requested = True
        time.sleep(10)
    raise RuntimeError(
        "GitHub Pages deployment unconfirmed after 10 minutes. Check the Pages workflow in Actions."
    )


class Publisher:
    def __init__(self, repo):
        self.repo = Path(repo).resolve()

    def require_main(self):
        """Allow detached Actions checkouts of main and local main checkouts."""
        ref = os.environ.get("GITHUB_REF")
        if ref is None:
            ref = "refs/heads/" + self.git("branch", "--show-current").decode().strip()
        if ref != "refs/heads/main":
            raise ValueError("Public genus releases and trees require main")

    def assets_changed(self, before, after):
        workflow = ".github/workflows/prerelease-genus.yml"
        updated_workflow = self.blob(after, workflow)
        if updated_workflow is not None and self.blob(before, workflow) != updated_workflow:
            return True
        for table in ("config/sample_metadata.tsv", "config/ictv_exemplars.tsv", "config/specimen_metadata.jsonl"):
            if self.blob(before, table) != self.blob(after, table):
                return True
        for name in ("specimen_view.py", "specimen_report.py"):
            path = "scanellome_db/" + name
            old = self.blob(before, path)
            if old is not None and old != self.blob(after, path):
                return True
        # Moving identical files should not trigger a Pages deployment.
        for name in (
            "initial.json", "shell.html", "client.js", "ui.html", "reader.js",
            "viewer-source.zip", "render_pages.py", "comparisons.py", "sample_info.py", "release_hosts.py",
            "tree_assets.py",
        ):
            path = "scanellome_db/visualization/" + name
            old = self.blob(before, path)
            if old is None:
                old = self.blob(before, ".github/scripts/scanellome/" + name)
            new = self.blob(after, path)
            if new is not None and old != new:
                return True
        return False

    def git(self, *args, cwd=None):
        return run("git", *args, cwd=self.repo if cwd is None else cwd)

    def blob(self, ref, path):
        entry = self.git("ls-tree", ref, "--", path).decode().strip()
        if not entry:
            return None
        if not entry.startswith(("100644 blob ", "100755 blob ")):
            raise ValueError(f"Expected a regular file - {path}")
        return self.git("show", f"{ref}:{path}")

    def candidates(self, before, after):
        for sha in (before, after):
            if not re.fullmatch("[0-9a-f]{40}", sha) or sha == "0" * 40:
                raise ValueError(
                    "Two existing commits are required. Branch creation is unsupported."
                )
            self.git("cat-file", "-e", f"{sha}^{{commit}}")
        paths = self.git(
            "diff",
            "--name-only",
            "--diff-filter=A",
            "--no-renames",
            "-z",
            before,
            after,
            "--",
            "FASTA/",
        )
        found = []
        for raw in paths.split(b"\x00"):
            if not raw:
                continue
            path = raw.decode("utf-8")
            match = NAME.fullmatch(path)
            if not match or match[1] not in PRERELEASE_GENERA:
                continue
            genus, number = match.groups()
            data = self.blob(after, path)
            records = read_fasta(data, genus)
            found.append(
                dict(
                    path=path,
                    genus=genus,
                    version=number,
                    tag=Path(path).stem,
                    data=data,
                    records=records,
                )
            )
        return sorted(found, key=lambda item: (item["genus"], version(item["version"])))

    def release_notes(self, item, target):
        older = []
        for path in (
            self.git("ls-tree", "-r", "--name-only", target, "--", "FASTA/")
            .decode()
            .splitlines()
        ):
            match = NAME.fullmatch(path)
            if (
                match
                and match[1] == item["genus"]
                and (historical_version(match[2]) < version(item["version"]))
            ):
                older.append((historical_version(match[2]), path))
        current = item["records"]
        lines = ["Changelog:", "", f"[{item['version']}]:", ""]
        if not older:
            lines.append(
                f"- {len(current)} representative sequences (first published version for this genus)."
            )
        else:
            _, previous_path = max(older)
            old = read_fasta(
                self.blob(target, previous_path), item["genus"], strict=False
            )
            added, removed = (current.keys() - old.keys(), old.keys() - current.keys())
            shared = current.keys() & old.keys()
            lines.append(
                f"- +{len(added)} representative sequences ({len(current)} total)."
            )
            if removed:
                lines.append(f"- Removed {len(removed)} previous representatives.")
            changed = sum((current[acc][0] != old[acc][0] for acc in shared))
            reassigned = sum(
                (
                    current[acc][1].get("SPECIES") != old[acc][1].get("SPECIES")
                    for acc in shared
                )
            )
            annotations = sum((current[acc][1] != old[acc][1] for acc in shared))
            if changed:
                lines.append(
                    f"- Updated nucleotide sequences for {changed} existing representatives."
                )
            if reassigned:
                lines.append(
                    f"- Updated species assignments for {reassigned} existing representatives."
                )
            ictv_only = annotations and all(
                ({**old[acc][1], "ICTV": "True"} == current[acc][1] for acc in shared)
            )
            if ictv_only:
                lines.append("- Added `ICTV=True` annotations to FASTA headers.")
            elif annotations:
                lines.append(
                    f"- Updated FASTA annotations for {annotations} existing representatives."
                )
            lines.extend(["", f"Previous FASTA: `{Path(previous_path).name}`."])
        return "\n".join(lines) + "\n"

    def tag_commit(self, tag):
        result = subprocess.run(
            ["git", "show-ref", "--verify", "--quiet", f"refs/tags/{tag}"],
            cwd=self.repo,
        )
        if result.returncode == 1:
            return None
        if result.returncode:
            raise RuntimeError(f"Cannot read tag {tag}")
        return self.git("rev-parse", f"refs/tags/{tag}^{{commit}}").decode().strip()

    def check_version(self, item, target):
        versions = []
        for path in (
            self.git("ls-tree", "-r", "--name-only", target, "--", "FASTA/")
            .decode()
            .splitlines()
        ):
            match = NAME.fullmatch(path)
            if match and match[1] == item["genus"] and (path != item["path"]):
                versions.append((historical_version(match[2]), match[2]))
        for tag in (
            self.git("tag", "--list", item["genus"] + "_20*").decode().splitlines()
        ):
            match = NAME.fullmatch("FASTA/" + tag + ".fasta")
            if match:
                versions.append((historical_version(match[2]), match[2]))
        if versions:
            latest, label = max(versions)
            if version(item["version"]) <= latest:
                raise ValueError(
                    f"{item['tag']} must be newer than {label}."
                )

    def check_existing(self, item, target):
        present = self.blob(target, item["path"])
        if present is not None and present != item["data"]:
            raise ValueError(
                f"{item['path']} already exists with different content. Choose a new version."
            )
        commit = self.tag_commit(item["tag"])
        if commit:
            if self.blob(commit, item["path"]) != item["data"]:
                raise ValueError(f"Incompatible existing tag - {item['tag']}")
            self.git("merge-base", "--is-ancestor", commit, target)
        else:
            self.check_version(item, target)
        return commit

    def publish_items(self, items, after, api, dry_run=False, published=None):
        self.git(
            "fetch",
            "origin",
            f"+refs/heads/{BRANCH}:refs/remotes/origin/{BRANCH}",
            "--tags",
        )
        target = f"refs/remotes/origin/{BRANCH}"
        for item in items:
            self.check_existing(item, target)
            self.release_notes(item, target)
        if dry_run:
            for item in items:
                print(f"Ready to publish - {item['tag']}\n{self.release_notes(item, target)}")
            return
        with tempfile.TemporaryDirectory(prefix="scanellome-publication-") as temporary:
            checkout = Path(temporary) / "publication"
            self.git("worktree", "add", "--detach", str(checkout), target)
            try:
                for item in items:
                    current = (
                        self.git("rev-parse", "HEAD", cwd=checkout).decode().strip()
                    )
                    commit = self.check_existing(item, current)
                    notes = self.release_notes(
                        item, f"{commit}^" if commit else current
                    )
                    release = api.get_release(item["tag"])
                    if release and (not commit):
                        raise ValueError(
                            f"Existing prerelease has no compatible tag - {item['tag']}"
                        )
                    if not commit:
                        path = checkout / item["path"]
                        if self.blob(current, item["path"]) is None:
                            path.parent.mkdir(parents=True, exist_ok=True)
                            path.write_bytes(item["data"])
                            self.git("add", "--", item["path"], cwd=checkout)
                        for old_path in (
                            self.git(
                                "ls-tree", "-r", "--name-only", current, "--", "FASTA/"
                            )
                            .decode()
                            .splitlines()
                        ):
                            match = NAME.fullmatch(old_path)
                            if (
                                match
                                and match[1] == item["genus"]
                                and (old_path != item["path"])
                            ):
                                self.git("rm", "--", old_path, cwd=checkout)
                        if self.git("diff", "--cached", "--name-only", cwd=checkout):
                            message = f"Add {item['genus']} {item['version']}: {len(item['records'])} representatives\n\nSource-main: {after}"
                            self.git(
                                "-c",
                                "user.name=github-actions[bot]",
                                "-c",
                                "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                                "commit",
                                "-m",
                                message,
                                cwd=checkout,
                            )
                        commit = (
                            self.git("rev-parse", "HEAD", cwd=checkout).decode().strip()
                        )
                        self.git(
                            "push",
                            "--atomic",
                            "origin",
                            f"{commit}:refs/heads/{BRANCH}",
                            f"{commit}:refs/tags/{item['tag']}",
                        )
                    if release is None:
                        release = api.create_release(item, notes)
                    if not api.verify_asset(release, item):
                        if not release["draft"]:
                            raise ValueError(
                                f"Published release is missing the expected FASTA - {item['tag']}"
                            )
                        api.upload(release, item)
                        release = api.request(f"/releases/{release['id']}")
                        if not api.verify_asset(release, item):
                            raise ValueError(
                                f"Missing release asset after upload - {item['tag']}"
                            )
                    if release["draft"]:
                        release = api.publish(release)
                    if published is not None:
                        published.append(item)
                    status = (
                        "prerelease"
                        if release["prerelease"]
                        else "approved release"
                    )
                    print(
                        f"{item['tag']} - {status}, {len(item['records'])} representatives. {release['html_url']}"
                    )
                    summary = os.environ.get("GITHUB_STEP_SUMMARY")
                    if summary:
                        with open(summary, "a", encoding="utf-8") as handle:
                            handle.write(
                                f"- [{item['tag']}]({release['html_url']}) - {len(item['records'])} representatives, {status}.\n"
                            )
            finally:
                self.git("worktree", "remove", "--force", str(checkout))

    def commit_pages(self, api, planner, message, *, before_push=None, attempts=3):
        """Plan against the latest Pages commit and publish with a normal Git push."""
        if type(attempts) is not int or attempts < 1:
            raise ValueError("Expected a positive Pages attempt count")

        def check_publisher():
            # Only candidate tree jobs opt in. The tree producer SHA is independent.
            revision = os.environ.get("SCANELLOME_PUBLISHER_SHA")
            if not revision:
                return
            self.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
            current = self.git("rev-parse", "refs/remotes/origin/dev").decode().strip()
            if current != revision:
                print(f"::notice::Publisher changed from {revision} to {current}. Refreshing candidate pages.")
                raise SystemExit(75)

        check_publisher()
        settings = api.request("/pages")
        source = settings.get("source", {})
        if (
            settings.get("build_type", "legacy") != "legacy"
            or source.get("branch") != PAGES_BRANCH
            or source.get("path") != "/"
        ):
            raise ValueError("Set GitHub Pages to publish from the root of gh-pages.")

        def fetch():
            self.git(
                "fetch", "origin",
                f"+refs/heads/{PAGES_BRANCH}:refs/remotes/origin/{PAGES_BRANCH}",
            )
            return self.git("rev-parse", f"origin/{PAGES_BRANCH}").decode().strip()

        def validate_files(checkout, files):
            if not isinstance(files, dict):
                raise ValueError("Pages planner must return a file mapping")
            for relative, content in files.items():
                if (
                    not isinstance(relative, str)
                    or not relative
                    or "\\" in relative
                    or "\x00" in relative
                    or any(part in {"", ".", ".."} or part.lower() == ".git"
                           for part in relative.split("/"))
                    or not isinstance(content, bytes)
                ):
                    raise ValueError("Expected a safe relative Pages path and bytes")
                target = checkout / relative
                if target.is_absolute() and checkout not in target.parents:
                    raise ValueError("Pages output escapes its checkout")
                if any(p.is_symlink() for p in (target, *target.parents) if p != checkout and checkout in p.parents):
                    raise ValueError("Unexpected symlink in Pages output")
                if target.exists() and not target.is_file():
                    raise ValueError("Pages output must replace a regular file")
                if any(str(parent) in files for parent in Path(relative).parents if str(parent) != "."):
                    raise ValueError("Pages file and directory paths overlap")

        expected = None
        for attempt in range(attempts):
            base = fetch()
            retry = False
            with tempfile.TemporaryDirectory(prefix="scanellome-pages-") as temporary:
                checkout = Path(temporary) / "pages"
                self.git("worktree", "add", "--detach", str(checkout), base)
                try:
                    files = planner(checkout)
                    validate_files(checkout, files)
                    if "candidates/catalog.json" in files:
                        from .iq_links import attach
                        attach(checkout, files)
                    from .visualization.tree_assets import obsolete_assets
                    from .review_privacy import obsolete_downloads

                    removed = obsolete_assets(checkout, files) | obsolete_downloads(checkout, files, service=self)
                    for relative in removed:
                        (checkout / relative).unlink()
                    for relative, content in files.items():
                        target = checkout / relative
                        target.parent.mkdir(parents=True, exist_ok=True)
                        target.write_bytes(content)
                    if files:
                        self.git("--literal-pathspecs", "add", "--", *files, *sorted(removed), cwd=checkout)
                    staged = self.git(
                        "diff", "--cached", "--name-only", "--no-renames", "-z", cwd=checkout
                    ).decode().split("\x00")
                    changed = {path for path in staged if path}
                    if not changed <= files.keys() | removed:
                        raise ValueError("Pages planner staged an unexpected file")
                    if changed:
                        self.git(
                            "-c", "user.name=github-actions[bot]",
                            "-c", "user.email=41898282+github-actions[bot]@users.noreply.github.com",
                            "commit", "-m", message, cwd=checkout,
                        )
                    expected = self.git("rev-parse", "HEAD", cwd=checkout).decode().strip()
                    if before_push is not None:
                        before_push(checkout)
                    check_publisher()
                    if changed:
                        try:
                            self.git("push", "origin", f"{expected}:refs/heads/{PAGES_BRANCH}")
                        except RuntimeError:
                            latest = fetch()
                            if latest == base:
                                raise
                            self.git("merge-base", "--is-ancestor", base, latest)
                            retry = True
                    else:
                        latest = fetch()
                        if latest != base:
                            self.git("merge-base", "--is-ancestor", base, latest)
                            retry = True
                finally:
                    self.git("worktree", "remove", "--force", str(checkout))
            if not retry:
                break
            if attempt + 1 == attempts:
                raise RuntimeError("Pages changed during each publication attempt; retry the run")
        confirm_pages(expected, api, settings)
        # Catch a push to dev between the final check and Pages deployment.
        check_publisher()
        return expected

    def update_pages(self, items, api, revision, bootstrap=False, *, defer_trees=False):
        failures = []

        def planner(checkout):
            nonlocal failures
            path = checkout / "index.html"
            original = path.read_text(encoding="utf-8")
            updated = update_index(refresh_primates(original, api), items)
            try:
                from .visualization.publish import plan

                updated, additions, failures = plan(
                    checkout, updated, [] if defer_trees else items, revision, bootstrap, self.repo, web=True
                )
            except Exception as exc:
                additions = {}
                failures = [f"Previous trees retained. {exc}"]
            for failure in failures:
                print("::warning::" + failure.replace("\n", " "))
            return {**additions, "index.html": updated.encode("utf-8")}

        label = ", ".join(item["tag"] for item in items) or "viewer and tree catalog"
        self.commit_pages(api, planner, "Update SCANellome Database - " + label)
        if failures:
            raise RuntimeError("Tree publication incomplete. " + " | ".join(failures))


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--repo", type=Path, default=Path.cwd())
    cli.add_argument("--defer-trees", action="store_true", help="Publish FASTAs now and send genera to independent IQ-TREE jobs")
    cli.add_argument("--before", required=True)
    cli.add_argument("--after", required=True)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument(
        "--dry-run",
        action="store_true",
        help="Prepare release notes without publishing (default)",
    )
    mode.add_argument(
        "--publish",
        action="store_true",
        help="Publish branches, tags, prereleases and GitHub Pages",
    )
    cli.add_argument("--github-repository", default="Laubscher/Anelloviruses")
    args = cli.parse_args(argv)
    args.dry_run = not args.publish
    try:
        service = Publisher(args.repo)
        if args.publish:
            service.require_main()
        items = service.candidates(args.before, args.after)
        bootstrap = service.assets_changed(args.before, args.after)
        if not items and not bootstrap:
            print("No new genus FASTA files to publish.")
            return 0
        api = None
        if not args.dry_run:
            if service.git("rev-parse", "HEAD").decode().strip() != args.after:
                raise ValueError(
                    "Check out the commit to publish first"
                )
            token = os.getenv("GH_TOKEN") or os.getenv("GITHUB_TOKEN")
            if not token:
                raise ValueError("Set GH_TOKEN before publishing")
            api = GitHub(args.github_repository, token)
        published = []
        try:
            if items:
                service.publish_items(items, args.after, api, args.dry_run, published)
            if bootstrap and args.dry_run:
                from .visualization.publish import initial

                print(f"Verified {len(initial())} initial trees")
        finally:
            if not args.dry_run and (published or bootstrap):
                service.update_pages(published, api, args.after, bootstrap, defer_trees=args.defer_trees)
        if args.defer_trees and not args.dry_run and published and os.environ.get("GITHUB_OUTPUT"):
            from .config import GENERA
            aliases = [k for k, g in GENERA.items() if any(item["genus"] == g for item in published)]
            with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as stream:
                print("genera=" + json.dumps(aliases), file=stream)
    except (ValueError, RuntimeError, OSError) as exc:
        print(f"Error - {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
