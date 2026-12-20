"""Refresh the interface and metadata of existing candidate trees."""

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import re


HERE = Path(__file__).parent / "visualization"


def _refresh_review(directory, genus, catalog_entry, current_state=None, choices=None, host_rows=(),
                    review_registry=None, history=None, references=None):
    """Refresh a published snapshot, enabling actions only when its revision matches dev."""
    from .candidate_pages import render_review, state_files

    page = directory / "review.html"
    review = directory / "review.json"
    state = directory / "state.json"
    if any(path.is_symlink() for path in (directory, page, review, state, directory / "sequences")):
        raise ValueError("Candidate review cannot use symlinks")
    if not page.is_file() or not review.is_file() or not state.is_file():
        return None
    previous = page.read_bytes()
    data = {"review.json": review.read_bytes()}
    review_data = json.loads(data["review.json"])
    records = review_data.get("records")
    state_raw = state.read_bytes()
    digest = hashlib.sha256(state_raw).hexdigest()
    snapshot = json.loads(state_raw)
    current = current_state == state_raw and catalog_entry.get("state_sha256") == digest
    if records:
        checksums = state_files(snapshot)
        current = current and snapshot.get("review_sha256") == hashlib.sha256(data["review.json"]).hexdigest()
        for filename in ("representatives.fasta", "all_sequences.fasta", "members.json", "tree_snapshot.json", "samples.json"):
            source = directory / filename
            if source.is_symlink():
                raise ValueError("Candidate file cannot be a symlink")
            if source.is_file():
                data[filename] = source.read_bytes()
            if filename in checksums:
                current = (current and filename in data and
                           hashlib.sha256(data[filename]).hexdigest() == snapshot.get(checksums[filename]))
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
            current = False
            continue
        data[name] = path.read_bytes()
        current = current and hashlib.sha256(data[name]).hexdigest() == row.get("file_sha256")
    no_hits = set(catalog_entry.get("no_hit_accessions", []))
    no_hits.update(re.findall(r'\?no_hit=([A-Za-z0-9_.-]+)"', previous.decode()))
    bundle = {"files": data, "state": snapshot, "review_history": history}
    if current:
        bundle["state_sha256"] = digest
        bundle["accepted_references"] = references or {}
        bundle["review_lookup"] = {"HOST": host_rows}
        if review_registry is not None:
            bundle["review_registry"] = review_registry
        if choices:
            bundle["published_choices"] = choices
    else:
        bundle["review_outdated"] = True
    multiple = catalog_entry.get("multiple_species_accessions", [])
    refreshed = render_review(genus, bundle, no_hits, multiple).encode()
    return refreshed if refreshed != previous else None


def refresh_pages(pages, *, current_states, history=None, web=False, host_rows=(), review_registry=None, repo=None,
                  references=None):
    """Replace candidate UI without changing trees, sequences or releases."""
    from .candidate_pages import _open_accessions_link, _refresh_listing_header, review_references
    from .config import GENERA
    from .sample_metadata import validate_samples
    from .visualization.sample_info import add_isolates, mark_exemplars
    from .visualization.tree_assets import cached_comparison, restore_alignments
    from .visualization.render_pages import candidate_fasta_link, render_preview

    pages = Path(pages)
    files = {"candidates/viewer-source.zip": (HERE / "viewer-source.zip").read_bytes()}
    known = {name.lower(): name for name in GENERA.values()}
    catalog = pages / "candidates/catalog.json"
    if catalog.is_symlink():
        raise ValueError("Candidate catalog cannot be a symlink")
    entries = json.loads(catalog.read_bytes())["genera"] if catalog.is_file() else {}
    if references is None:
        references = review_references(repo)
    choices = {}
    samples = {}
    for path in sorted((pages / "candidates").glob("*.html")):
        match = re.fullmatch(r"([a-z]+)(?:-([a-z]+))?\.html", path.name)
        if not match or (match[1] not in known and path.name != "index.html"):
            continue
        if path.is_symlink():
            raise ValueError("Candidate page cannot be a symlink")
        document = path.read_text()
        matches = re.findall(r'<script type="application/json" id="payload">([^<]+)</script>', document)
        if not matches:
            updated = _refresh_listing_header(document)
            if path.name == "index.html" and re.search(r"<th>Open (?:review|accessions)</th>", document):
                # Upgrade only the review column. Keep existing links and unrelated markup.
                updated = updated.replace("<th>Open review</th>", "<th>Open accessions</th>")
                updated = re.sub(
                    r"(<tr><td>([A-Za-z]+)</td>(?:<td>[0-9]+</td>){3}<td>)(?:(?!</td>).)*(?=</td>)",
                    lambda m: m[1] + _open_accessions_link(m[2], pages) if m[2] in known.values() else m[0],
                    updated,
                )
            for slug, name in known.items():
                if path.name != "index.html" and match[1] != slug:
                    continue
                entry = entries.get(name, {})
                for filename, total in (("all_sequences.fasta", "sequences"),
                                        ("representatives.fasta", "representatives")):
                    href = re.escape(f"{slug}/{filename}")
                    updated = re.sub(f'<a download href="{href}">[^<]*</a>',
                                     candidate_fasta_link(slug, filename, entry.get(total)), updated)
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
        record = restore_alignments(path, payload["sets"][slug])
        if record.get("name") != genus:
            raise ValueError("Candidate page genus differs from its filename")
        review = record.get("preview", {})
        expected = "whole" if review.get("whole_tree") is True else (review.get("group") or "").lower()
        if (match[2] or "") != expected:
            raise ValueError("Candidate page scope differs from its filename")
        publication = record.get("candidate_publication", {})
        raw = current_states.get(genus)
        digest = hashlib.sha256(raw).hexdigest() if raw is not None else None
        current = (digest is not None and publication.get("status") == "current"
                   and publication.get("state_sha256") == digest
                   and entries.get(genus, {}).get("state_sha256") == digest)
        for field in ("annotation_context", "curation_context"):
            context = record.get(field)
            if (not current or not isinstance(context, dict) or context.get("genus") != genus
                    or context.get("state_sha256") != digest):
                record.pop(field, None)
        context = record.get("curation_context") or {}
        if expected == "whole" and digest and context.get("state_sha256") == digest and context.get("no_hits"):
            choices[slug] = {k: context[k] for k in ("no_hit_groups", "no_hit_hosts", "no_hit_next", "no_hit_species")
                             if k in context}
        if history:
            if slug not in samples:
                directory = pages / "candidates" / slug
                state, data = directory / "state.json", directory / "samples.json"
                if any(p.is_symlink() for p in (directory, state, data)):
                    raise ValueError("Candidate metadata cannot use symlinks")
                samples[slug] = {}
                if state.is_file() and data.is_file():
                    raw_state, raw_samples = state.read_bytes(), data.read_bytes()
                    if (hashlib.sha256(raw_state).hexdigest() == publication.get("state_sha256")
                            and hashlib.sha256(raw_samples).hexdigest() == json.loads(raw_state).get("samples_sha256")):
                        samples[slug] = validate_samples(json.loads(raw_samples))
            add_isolates(record, samples[slug], history)
        mark_exemplars(record, repo)
        cached = cached_comparison(path, document, slug, web=web)
        files["candidates/" + path.name] = render_preview(
            record, public=True, cached_comparison=cached, assets=files if web else None
        ).encode()
    for slug, name in known.items():
        updated = _refresh_review(pages / "candidates" / slug, name, entries.get(name, {}),
                                  current_states.get(name), choices.get(slug), host_rows, review_registry, history, references)
        if updated is not None:
            files[f"candidates/{slug}/review.html"] = updated
    return files


def publish_pages(repo, *, token):
    from .backfill_samples import read_table
    from .candidate_actions import git_credentials
    from .candidate_pages import review_references
    from .config import GENERA
    from .publication import GitHub, Publisher
    from .registry import parse

    if not token:
        raise ValueError("Set GH_TOKEN to publish the candidate interface")
    service = Publisher(repo)

    with git_credentials(token):
        service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
        registry_data = service.blob("origin/dev", "src/accessions.tsv")
        registry = parse(registry_data) if registry_data else None
        references = review_references(repo, service=service, ref="origin/dev", registry=registry)
        planned_states = {}

        def planner(pages):
            states = {genus: service.blob("origin/dev", "candidates/" + genus + "/state.json")
                      for genus in GENERA.values()}
            planned_states.clear()
            planned_states.update(states)
            hosts = (service.blob("origin/dev", "src/lookUpTable/HOST.csv") or b"").decode("utf-8-sig")
            return refresh_pages(pages, current_states=states, history=read_table(repo), web=True, repo=repo,
                                 host_rows=list(csv.reader(hosts.splitlines())), review_registry=registry,
                                 references=references)

        def before_push(_pages):
            service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
            if service.blob("origin/dev", "src/accessions.tsv") != registry_data:
                raise ValueError("Accession registry changed. Refresh the candidate interface again.")
            if references != review_references(repo, service=service, ref="origin/dev", registry=registry):
                raise ValueError("Reference decisions changed. Refresh the candidate interface again.")
            for genus, state in planned_states.items():
                if service.blob("origin/dev", "candidates/" + genus + "/state.json") != state:
                    raise ValueError("Candidate state changed; run the interface publication again")

        return service.commit_pages(
            GitHub("Laubscher/Anelloviruses", token), planner,
            "Refresh candidate interface and sample metadata", before_push=before_push,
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
