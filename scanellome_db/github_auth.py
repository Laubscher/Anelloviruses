"""Publish candidate account controls without rebuilding trees."""

import argparse
from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import re


HERE = Path(__file__).parent / "visualization"


def _refresh_review(directory, genus, catalog_entry):
    """Rebuild the review HTML from the same published snapshot, never from dev."""
    from .candidate_pages import render_review

    page = directory / "review.html"
    review = directory / "review.json"
    state = directory / "state.json"
    if any(path.is_symlink() for path in (directory, page, review, state, directory / "sequences")):
        raise ValueError("Candidate review cannot use symlinks")
    if not page.is_file() or not review.is_file() or not state.is_file():
        return None
    previous = page.read_bytes()
    if b"<th>Sequence</th>" not in previous and b">Sequence FASTA</a>" not in previous:
        return None
    data = {"review.json": review.read_bytes()}
    records = json.loads(data["review.json"]).get("records")
    if not isinstance(records, dict):
        return None
    for row in records.values():
        name = row.get("sequence_file", "")
        if not re.fullmatch(r"sequences/[a-f0-9]{64}\.fasta", name):
            raise ValueError("Invalid review sequence path")
        path = directory / name
        if path.is_symlink():
            raise ValueError("Review sequence cannot be a symlink")
        if not path.is_file():
            return None
        data[name] = path.read_bytes()
    no_hits = set(catalog_entry.get("no_hit_accessions", []))
    no_hits.update(re.findall(r'\?no_hit=([A-Za-z0-9_.-]+)"', previous.decode()))
    bundle = {"files": data, "state": json.loads(state.read_bytes())}
    return render_review(genus, bundle, no_hits).encode()


def refresh_pages(pages, *, current_states):
    """Replace candidate UI without changing trees, sequences or releases."""
    from .config import GENERA
    from .visualization.render_pages import candidate_fasta_link, render_preview

    pages = Path(pages)
    files = {"candidates/viewer-source.zip": (HERE / "viewer-source.zip").read_bytes()}
    known = {name.lower(): name for name in GENERA.values()}
    catalog = pages / "candidates/catalog.json"
    if catalog.is_symlink():
        raise ValueError("Candidate catalog cannot be a symlink")
    entries = json.loads(catalog.read_bytes())["genera"] if catalog.is_file() else {}
    for slug, name in known.items():
        updated = _refresh_review(pages / "candidates" / slug, name, entries.get(name, {}))
        if updated is not None:
            files[f"candidates/{slug}/review.html"] = updated
    for path in sorted((pages / "candidates").glob("*.html")):
        match = re.fullmatch(r"([a-z]+)(?:-([a-z]+))?\.html", path.name)
        if not match or (match[1] not in known and path.name != "index.html"):
            continue
        if path.is_symlink():
            raise ValueError("Candidate page cannot be a symlink")
        document = path.read_text()
        matches = re.findall(r'<script type="application/json" id="payload">([^<]+)</script>', document)
        if not matches:
            # Static catalog and group lists have no viewer payload. Update their
            # download links in place without changing the published snapshot.
            updated = document
            for slug, name in known.items():
                if path.name != "index.html" and match[1] != slug:
                    continue
                entry = entries.get(name, {})
                for filename, label, count in (
                    ("all_sequences.fasta", "All candidate sequences", entry.get("sequences")),
                    ("representatives.fasta", "Candidate FASTA", entry.get("representatives")),
                ):
                    old = f'<a download href="{slug}/{filename}">{label}</a>'
                    if old in updated:
                        updated = updated.replace(old, candidate_fasta_link(slug, filename, count))
            if updated != document:
                files["candidates/" + path.name] = updated.encode()
            continue
        if path.name == "index.html":
            continue
        if len(matches) != 1:
            raise ValueError("Expected one candidate page payload")
        payload = json.loads(matches[0])
        slug, genus = match[1], known[match[1]]
        if (payload.get("mode") != "preview" or payload.get("public") is not True
                or payload.get("initial") != slug or set(payload.get("sets", {})) != {slug}):
            raise ValueError("Unexpected candidate page payload")
        record = deepcopy(payload["sets"][slug])
        if record.get("name") != genus:
            raise ValueError("Candidate page genus differs from its filename")
        review = record.get("preview", {})
        expected = "whole" if review.get("whole_tree") is True else (review.get("group") or "").lower()
        if (match[2] or "") != expected:
            raise ValueError("Candidate page scope differs from its filename")
        publication = record.get("candidate_publication", {})
        raw = current_states.get(genus)
        digest = hashlib.sha256(raw).hexdigest() if raw is not None else None
        if publication.get("status") != "current" or publication.get("state_sha256") != digest:
            record.pop("annotation_context", None)
            record.pop("curation_context", None)
        files["candidates/" + path.name] = render_preview(record, public=True).encode()
    return files


def publish_pages(repo, *, token):
    from .candidate_actions import git_credentials
    from .config import GENERA
    from .publication import GitHub, Publisher

    if not token:
        raise ValueError("Set GH_TOKEN to publish the candidate interface")
    service = Publisher(repo)

    with git_credentials(token):
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
        planned_states = {}

        def planner(pages):
            states = {genus: service.blob("origin/dev", "candidates/" + genus + "/state.json")
                      for genus in GENERA.values()}
            planned_states.clear()
            planned_states.update(states)
            return refresh_pages(pages, current_states=states)

        def before_push(_pages):
            service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
            for genus, state in planned_states.items():
                if service.blob("origin/dev", "candidates/" + genus + "/state.json") != state:
                    raise ValueError("Candidate state changed; run the interface publication again")

        return service.commit_pages(
            GitHub("Laubscher/Anelloviruses", token), planner,
            "+ shared GitHub session controls", before_push=before_push,
        )


def main(argv=None):
    parser = argparse.ArgumentParser(description="Publish the candidate interface without rebuilding trees")
    parser.add_argument("--repo", default=".")
    parser.add_argument("--publish-pages", action="store_true")
    args = parser.parse_args(argv)
    if args.publish_pages:
        publish_pages(args.repo, token=os.environ.get("GH_TOKEN", ""))
    else:
        parser.error("Use --publish-pages to refresh the public candidate interface")


if __name__ == "__main__":
    main()
