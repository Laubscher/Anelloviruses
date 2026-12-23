"""Build candidate-side review data. The published phylogenies are read-only."""

from base64 import b64decode, b64encode
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import uuid

from .candidate_annotations import annotation_context, genotype
from .candidate_state import load_candidate, repository, sha
from .config import GENERA
from .link_audit import audit

ROOT = Path(__file__).with_name("visualization")
INDEX = "candidates/index.html"
PAGE = "candidates/taxonomy.html"
REQUESTS = ".github/requests/taxonomy"
SCHEMA = "scanellome-taxonomy-proposal-v1"
HASH = re.compile("[a-f0-9]{64}")


def _json(data):
    return json.dumps(data, separators=(",", ":"), sort_keys=True, ensure_ascii=True, allow_nan=False)


def _sources(repo, genus, service):
    # A queued tree job may have checked out a commit older than a saved proposal.
    directory = REQUESTS + "/" + genus
    if service is not None:
        ref = service.git("rev-parse", "origin/dev").decode().strip()
        if ref:
            if not re.fullmatch("[a-f0-9]{40}", ref):
                raise ValueError("Unexpected taxonomy revision")
            entries = service.git("ls-tree", "-lz", ref, "--", directory + "/")
            for entry in entries.split(b"\0"):
                if not entry:
                    continue
                info, _, name = entry.partition(b"\t")
                mode, kind, _, size = info.split()
                match = re.fullmatch(directory + r"/([a-f0-9-]{36})\.json", name.decode("ascii", "replace"))
                if match and mode == b"100644" and kind == b"blob" and int(size) <= 1024 * 1024:
                    yield match[1], service.blob(ref, name.decode("ascii"))
            return
    root = repo.root / directory
    if root.resolve() != root:
        raise ValueError("Unexpected taxonomy request symlink")
    for path in sorted(root.glob("*.json")):
        if not path.is_symlink() and path.is_file() and path.stat().st_size <= 1024 * 1024:
            yield path.stem, path.read_bytes()


def _proposals(repo, genus, service=None):
    """Only expose typed proposal fields. No proposal can directly reclassify a record."""
    for stem, raw in _sources(repo, genus, service):
        try:
            value = json.loads(raw)
            if (str(uuid.UUID(stem, version=4)) != stem or value["request_id"] != stem
                    or value["schema"] != SCHEMA or value["genus"] != genus
                    or not HASH.fullmatch(value["state_sha256"])
                    or not re.fullmatch(r"20\d\d\.[1-9]\d*", value["release"])
                    or not re.fullmatch("[a-f0-9]{40}", value["revision"])
                    or not all(HASH.fullmatch(value["trees"][k]) for k in ("nt", "aa"))
                    or not isinstance(value["edits"], list) or not 1 <= len(value["edits"]) <= 5000):
                raise ValueError
            seen, edits = set(), []
            for row in value["edits"]:
                acc = row["accession"]
                if (not re.fullmatch(r"[A-Z][A-Z0-9_]*(?:\.\d+)?", acc) or acc in seen
                        or not HASH.fullmatch(row["sequence_sha256"])
                        or row["view"] not in ("nt", "aa")
                        or not isinstance(row["note"], str) or not 1 <= len(row["note"].strip()) <= 500
                        or not all(re.fullmatch(r"[A-Za-z0-9][a-zA-Z0-9_./%-]{0,127}", row[k])
                                   for k in ("species", "from_species"))
                        or not isinstance(row["from_genotype"], str) or len(row["from_genotype"]) > 64
                        or genotype(row["genotype"]) != row["genotype"]):
                    raise ValueError
                seen.add(acc)
                edits.append({k: row[k] for k in ("accession", "sequence_sha256", "from_species", "species",
                                                    "from_genotype", "genotype", "view", "note")})
            yield dict(request_id=stem, state_sha256=value["state_sha256"], release=value["release"],
                       revision=value["revision"], trees={k: value["trees"][k] for k in ("nt", "aa")}, edits=edits)
        except (KeyError, TypeError, ValueError, OSError, AttributeError):
            print("::warning::Skipped invalid taxonomy proposal for " + genus)


def snapshot(repo, genus, bundle, *, service=None):
    """Match public ORF1 codons without terminal stops, retain full candidate digests for edits."""
    from .candidate_pages import group_of, tree_inputs

    repo = repository(repo)
    files, state = bundle["files"], bundle["state"]
    if (genus not in GENERA.values() or state["genus"] != genus
            or sha(files["state.json"]) != bundle["state_sha256"] or json.loads(files["state.json"]) != state
            or sha(files["all_sequences.fasta"]) != state["all_sequences_sha256"]):
        raise ValueError("Candidate snapshot changed")
    records, _ = tree_inputs(genus, bundle)
    members = json.loads(files["members.json"])
    links = audit(repo, genus, bundle)
    tips = {}
    for acc, (sequence, meta) in records.items():
        member = members.get(acc, {})
        digest = sha(sequence.encode("ascii"))
        eligible = member.get("status") == "eligible" and member.get("sequence_sha256") == digest
        tips[acc] = dict(sequence_sha256=digest, coding_sha256=sha(sequence[:-3].encode("ascii")),
                         group=group_of(genus, meta) or "NA", species=meta["SPECIES"], genotype=meta["GENOTYPE"],
                         representative=member.get("representative") if eligible else None,
                         link=links.get(acc) if eligible else None)
    try:
        context = annotation_context(genus, bundle)
        context.pop("hosts", None)
        context.pop("host_conflicts", None)
        context["clusters"] = {rep: {k: row[k] for k in ("representative", "members", "cluster_sha256")}
                               for rep, row in context["clusters"].items()}
    except ValueError:
        context = None
    links = {k: v["link"] for k, v in tips.items() if v["link"] is not None}
    summary = Counter(item["status"] for item in links.values())
    summary["inherited_low"] = sum(bool(row["inherited"]) and row["status"] == "below_90" for row in links.values())
    summary["incomplete_panel"] = sum(row["incomplete_panel"] for row in links.values())
    return dict(schema="scanellome-taxonomy-v1", genus=genus, generation=state["generation"],
                target_version=state["target_version"], state_sha256=bundle["state_sha256"],
                tips=tips, summary=dict(summary), context=context, history=list(_proposals(repo, genus, service)))


def _auspice():
    """Allow only the bundled viewer's inline scripts in the inherited srcdoc policy."""
    source = (ROOT / "reader.js").read_text(encoding="utf-8")
    match = re.search(r'window\.SCAN_READER="([A-Za-z0-9+/=]+)";', source)
    if match is None:
        raise ValueError("Missing packaged Auspice reader")
    reader = gzip.decompress(b64decode(match[1], validate=True)).decode("utf-8")
    scripts = re.findall(r"<script>(.*?)</script>", reader, re.S)
    if not scripts or any(f'id="{key}">' not in reader for key in (
            "auspice-dataset", "scan-navigation", "scan-comparisons")):
        raise ValueError("Unexpected Auspice reader format")
    hashes = [b64encode(sha256(body.encode()).digest()).decode() for body in scripts]
    return match[1], " ".join(f"'sha256-{digest}'" for digest in dict.fromkeys(hashes))


def render(*, preview=None):
    """An offline preview has no token input or repository write capability."""
    from .candidate_pages import _site_header

    page = (ROOT / "taxonomy.html").read_text()
    styles, header = _site_header()
    logo = "../blue.png"
    if preview is not None:
        if "@@SITEHEADER@@" in page:
            logo = "data:image/png;base64," + b64encode((ROOT / "blue.png").read_bytes()).decode()
        public = "https://laubscher.github.io/Anelloviruses/"
        header = (header.replace("../blue.png", logo)
                  .replace('href="../index.html"', f'href="{public}index.html"')
                  .replace('href="index.html"', f'href="{public}candidates/index.html"'))
    else:
        account = ('<div id="github" class="row"><span id="githubAccount"></span>'
                   '<button id="githubSignIn" type="button">Connect GitHub</button>'
                   '<button id="githubSignOut" type="button" hidden>Disconnect</button></div>')
        header = header.replace('<div class="external">', account + '<div class="external">', 1)
    scripts = [] if preview is not None else ["github_auth.js", "annotation_client.js"]
    scripts.append("taxonomy.js")
    script = "\n".join((ROOT / name).read_text() for name in scripts)
    integrity = b64encode(sha256(script.encode()).digest()).decode()
    config = dict(genera=list(GENERA.values()), preview=preview)
    if "@@READERHASH@@" in page:
        config["reader"], hashes = _auspice()
        page = page.replace("@@READERHASH@@", hashes)
    data = _json(config).replace("<", r"\u003c")
    return (page.replace("@@CONNECT@@", "'none'" if preview is not None else "'self' https://api.github.com")
            .replace("@@SITEHEADER@@", header).replace("@@SITESTYLE@@", styles)
            .replace("@@LOGO@@", logo).replace("@@IMAGES@@", "data:" if preview is not None else "'self' data:")
            .replace("@@HASH@@", integrity).replace("@@SCRIPT@@", script)
            .replace("@@DATA@@", data)).encode()


def attach(pages, files, repo, *, states=None, current_states=None, service=None, specimens=None):
    """Refresh only checked-out snapshots. An outdated page cannot submit a newer state."""
    root = Path(pages)
    index = root / INDEX
    if INDEX not in files and not index.is_file():
        return
    if index.is_symlink() or index.parent.is_symlink():
        raise ValueError("Unexpected candidate index link")
    from .backfill_samples import read_table
    from .specimen_view import display_index, enrich_specimens
    from .repository import Repository
    root_repo = repo.root if isinstance(repo, Repository) else Path(repo)
    read = (lambda name: service.blob("origin/dev", name)) if service else None
    if specimens is None:
        specimens = display_index(root_repo, read=read)
    history = read_table(root_repo) if specimens else {}
    files[PAGE] = render()
    document = files[INDEX].decode() if INDEX in files else index.read_text()
    if 'id="taxonomy-link"' not in document:
        link = ('<p id="taxonomy-link"><a href="taxonomy.html"><strong>Taxonomic curation</strong></a>'
                ' &nbsp; Review public IQ-TREE copies and candidate representative links.</p>')
        document = re.sub(r"</h1\s*>", lambda m: m[0] + link, document, count=1, flags=re.I)
    for name in GENERA.values():
        anchor = 'href="' + name.lower() + '.html"'
        review = 'href="taxonomy.html?genus=' + name + '"'
        if review not in document:
            document = document.replace('<a ' + anchor, '<a ' + review + '>Taxonomy</a><br><a ' + anchor, 1)
    files[INDEX] = document.encode()
    for genus in (states if states is not None else GENERA.values()):
        if genus not in GENERA.values():
            continue
        bundle = states[genus] if states is not None else load_candidate(repo, genus)
        if not bundle or "all_sequences.fasta" not in bundle["files"]:
            continue
        if current_states is not None and current_states.get(genus) != bundle["files"]["state.json"]:
            continue
        data = snapshot(repo, genus, bundle, service=service)
        if specimens and data["tips"]:
            nodes = [{"name": key, "node_attrs": {}} for key in data["tips"]]
            view = {"json": {"meta": {}, "tree": {"children": nodes}}}
            samples = json.loads(bundle["files"].get("samples.json", b"{}"))
            enrich_specimens(view, specimens, samples, history)
            data["specimens"] = {n["name"]: n["node_attrs"] for n in nodes if n["node_attrs"]}
            data["specimen_references"] = view["json"].get("specimen_references", {})
        files["candidates/taxonomy/" + genus.lower() + ".json"] = _json(data).encode()
