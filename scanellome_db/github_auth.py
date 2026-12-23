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
                    review_registry=None, history=None, references=None, alerts=None, pending=None):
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
    prefix = "candidates/" + genus.lower() + "/"
    data = {"review.json": (pending or {}).get(prefix + "review.json") or review.read_bytes()}
    review_data = json.loads(data["review.json"])
    records = review_data.get("records")
    state_raw = (pending or {}).get(prefix + "state.json") or state.read_bytes()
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
    from .candidate_state import metadata_only
    for uid, row in records.items():
        if metadata_only(uid, row):
            continue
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
        bundle["start_alerts"] = alerts or {}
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


def _current_start_alerts(directory, genus, entry, raw, known):
    """Recompute from the same verified FASTA even when no new tree was built."""
    from .candidate_pages import _eligible, read_fasta, sha256
    from .start_alerts import collect

    if not raw or entry.get("state_sha256") != sha256(raw):
        return {}
    state = json.loads(raw)
    if not state.get("all_sequences_sha256"):
        return {}
    inputs = {}
    for name, field in (("all_sequences.fasta", "all_sequences_sha256"), ("members.json", "members_sha256")):
        path = directory / name
        if directory.is_symlink() or path.is_symlink() or not path.is_file():
            return {}
        inputs[name] = path.read_bytes()
        if sha256(inputs[name]) != state.get(field):
            return {}
    if not inputs["all_sequences.fasta"].strip():
        return {}
    records = read_fasta(inputs["all_sequences.fasta"], genus)
    members = json.loads(inputs["members.json"])
    return collect(records, _eligible(genus, records, members), known, members)


def refresh_pages(pages, *, current_states, history=None, web=False, host_rows=(), review_registry=None, repo=None,
                  references=None, specimens=None):
    """Refresh candidate UI, retiring raw downloads without rebuilding trees."""
    from .candidate_pages import _open_accessions_link, _refresh_listing_header, review_references
    from .config import GENERA
    from .review_privacy import refresh_published
    from . import start_alerts
    from .sample_metadata import validate_samples
    from .specimen_view import display_index, enrich_specimens
    from .visualization.sample_info import add_isolates, mark_exemplars
    from .visualization.tree_assets import cached_comparison, cached_protein_comparison, restore_alignments
    from .visualization.render_pages import candidate_fasta_link, render_preview

    pages = Path(pages)
    files = {"candidates/viewer-source.zip": (HERE / "viewer-source.zip").read_bytes()}
    known = {name.lower(): name for name in GENERA.values()}
    catalog = pages / "candidates/catalog.json"
    if catalog.is_symlink():
        raise ValueError("Candidate catalog cannot be a symlink")
    manifest = json.loads(catalog.read_bytes()) if catalog.is_file() else {"genera": {}}
    entries = manifest["genera"]
    rebound = refresh_published(pages, files, manifest, current_states)
    if references is None:
        references = review_references(repo)
    known_starts = start_alerts.known_starts(repo)
    from . import cluster_view
    orfs = {}
    alerts = {name: _current_start_alerts(pages / "candidates" / slug, name, entries.get(name, {}),
                                          current_states.get(name), known_starts)
              for slug, name in known.items()}
    if specimens is None and repo is not None:
        specimens = display_index(repo)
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
                if name in rebound:
                    generation = str(entry["generation"])
                    if path.name == "index.html":
                        updated = re.sub(r"(<tr><td>" + name + r"</td><td>)[0-9]+(?=</td>)",
                                         lambda m: m[1] + generation, updated)
                    else:
                        updated = re.sub(r"([Cc]andidate generation )[0-9]+", lambda m: m[1] + generation, updated)
                for filename, total in (("all_sequences.fasta", "sequences"),
                                        ("representatives.fasta", "representatives")):
                    href = re.escape(f"{slug}/{filename}")
                    updated = re.sub(f'<a download(?:="[^"]*")? href="{href}">[^<]*</a>',
                                     candidate_fasta_link(slug, filename, entry.get(total),
                                                          version=entry.get("target_version")), updated)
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
        if genus in rebound and publication.get("state_sha256") == rebound[genus]:
            entry = entries[genus]
            publication.update(state_sha256=entry["state_sha256"], generation=entry["generation"])
            for field in ("annotation_context", "curation_context"):
                context = record.get(field)
                if isinstance(context, dict) and context.get("state_sha256") == rebound[genus]:
                    context["state_sha256"] = entry["state_sha256"]
                    if "generation" in context:
                        context["generation"] = entry["generation"]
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
        if publication and entries.get(genus, {}).get("target_version"):
            publication["target_version"] = entries[genus]["target_version"]
        context = record.get("curation_context") or {}
        if expected == "whole" and digest and context.get("state_sha256") == digest and context.get("no_hits"):
            choices[slug] = {k: context[k] for k in ("no_hit_groups", "no_hit_hosts", "no_hit_next", "no_hit_species")
                             if k in context}
        if history or specimens:
            if slug not in samples:
                directory = pages / "candidates" / slug
                state, data = directory / "state.json", directory / "samples.json"
                if any(p.is_symlink() for p in (directory, state, data)):
                    raise ValueError("Candidate metadata cannot use symlinks")
                samples[slug] = {}
                if state.is_file() and data.is_file():
                    raw_state = files.get("candidates/" + slug + "/state.json") or state.read_bytes()
                    raw_samples = data.read_bytes()
                    if (hashlib.sha256(raw_state).hexdigest() == publication.get("state_sha256")
                            and hashlib.sha256(raw_samples).hexdigest() == json.loads(raw_state).get("samples_sha256")):
                        samples[slug] = validate_samples(json.loads(raw_samples))
            if history:
                add_isolates(record, samples[slug], history)
        enrich_specimens(record, specimens, samples.get(slug), history)
        start_alerts.attach(record, alerts[genus])
        mark_exemplars(record, repo)
        if current and genus not in orfs:
            orfs[genus] = cluster_view.from_pages(pages / "candidates" / slug, genus, json.loads(raw), repo)
        cluster_view.attach(record, orfs.get(genus) if current else None)
        cached = cached_comparison(path, document, slug, web=web)
        cached_aa = (cached_protein_comparison(path, document, record["aa_newick"], web=web)
                     if "iqtree" in record and not review.get("whole_tree") else None)
        files["candidates/" + path.name] = render_preview(
            record, public=True, cached_comparison=cached, cached_aa=cached_aa, assets=files if web else None
        ).encode()
    for slug, name in known.items():
        updated = _refresh_review(pages / "candidates" / slug, name, entries.get(name, {}),
                                  current_states.get(name), choices.get(slug), host_rows, review_registry, history, references,
                                  alerts[name], pending=files)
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
    from .unclassified import CandidateDownload

    if not token:
        raise ValueError("Set GH_TOKEN to publish the candidate interface")
    service = Publisher(repo)
    pending = CandidateDownload(service)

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
            specimens = pending.specimens()
            files = refresh_pages(pages, current_states=states, history=read_table(repo), web=True, repo=repo,
                                  host_rows=list(csv.reader(hosts.splitlines())), review_registry=registry,
                                  references=references,
                                  specimens=specimens)
            from . import taxonomic_review
            taxonomic_review.attach(pages, files, repo, service=service, current_states=states, specimens=specimens)
            return pending.plan(pages, files, specimens=specimens)

        def before_push(_pages):
            service.git("fetch", "origin", "+refs/heads/dev:refs/remotes/origin/dev")
            pending.verify()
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
