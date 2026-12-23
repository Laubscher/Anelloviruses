"""Complete only missing within-group comparisons. Candidate records are read-only."""
from collections import defaultdict
from contextlib import ExitStack
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from .candidate_links import _open_matrix
from .candidate_state import candidate_lease, load_candidate, repository
from .config import GENERA, GROUPS
from .core import digest
from .identity_store import PairArchive, catalogue
from .metadata import ALPHA_GROUPS

TIME_BUDGET = 4 * 60 * 60


def selection(genus, group, scope, table):
    if genus not in GROUPS:
        raise ValueError("Choose a genus with named groups (alpha, beta or gamma)")
    wanted = group.strip().upper()
    if wanted in {"N/A", "NA", "UNKNOWN", "UNCLASSIFIED"}:
        raise ValueError("Unassigned sequences are not a named group")
    if genus == GENERA["alpha"]:
        wanted = ALPHA_GROUPS.get(wanted, wanted.lower())
    groups = defaultdict(list)
    for key, (_, _, label, _, role, _) in sorted(table.items()):
        if label.lower() in {"n/a", "na", "unknown", "unclassified"}:
            continue
        if wanted and wanted != label:
            continue
        if scope == "representatives" and role != "representative":
            continue
        groups[label].append(key)
    if not groups:
        raise ValueError("No eligible records for the requested group and scope")
    return dict(sorted(groups.items()))


def fill(root: Path, genus: str, group: str, scope: str, max_pairs: int, output: Path):
    """One deterministic batch. Subsequent batches scan only holes in this selection."""
    if type(max_pairs) is not int or not 1 <= max_pairs <= 250000 or scope not in ("all", "representatives"):
        raise ValueError("Invalid scope or pair budget")
    repo = repository(root)
    output = Path(output).absolute()
    if output.resolve() != output or output.exists() or output == repo.root or any(
            output.is_relative_to(repo.root / name) for name in
            ("candidates", "src", ".git", ".github", "identities", "identities_nt", "FASTA", "config")):
        raise ValueError("Choose a new identity report directory outside the source data")
    deadline = monotonic() + TIME_BUDGET
    with candidate_lease(repo) as acquired, ExitStack() as stack:
        if not acquired:
            raise ValueError("Candidate processing is busy. Retry after it finishes.")
        bundle = load_candidate(repo, genus)
        if not bundle or "all_sequences.fasta" not in bundle["files"]:
            raise ValueError("A current candidate snapshot is required. Refresh representatives first.")
        files = bundle["files"]
        sequences = {}
        table = catalogue(genus, files, sequences=sequences)
        groups = selection(genus, group, scope, table)
        expected = sum(len(keys) * (len(keys) - 1) // 2 for keys in groups.values())
        book = stack.enter_context(PairArchive(repo.root, genus))
        book.project(table)
        reused = book.select(groups)
        limit = min(max_pairs, expected - reused)
        matrix = None
        computed = from_blocks = 0
        stopped = False
        for keys in groups.values():
            if computed == limit or stopped:
                break
            for a, b in book.missing(keys):
                if monotonic() >= deadline:
                    stopped = True
                    break
                block = book.seed.lookup(a, b, table[a][0], table[b][0])
                if block is not None:
                    matches, n = block
                    from_blocks += 1
                else:
                    if matrix is None:
                        matrix = stack.enter_context(_open_matrix(repo.root))
                    _, matches, n = matrix.compare(sequences[a], sequences[b])
                book.add(a, b, matches, n)
                computed += 1
                if computed % 512 == 0 and matrix is not None:
                    matrix.checkpoint()
                    print(f"Completed {computed:,} of {limit:,} missing pairs in this batch", flush=True)
                if computed == limit:
                    break
        output.parent.mkdir(parents=True, exist_ok=True)
        entries = json.loads(files["members.json"])
        with TemporaryDirectory(prefix="pair-report-", dir=output.parent) as tmp:
            report = Path(tmp)
            saved = book.export(report, table, files["state.json"], selected=True)
            if saved["report_pairs"] != reused + computed:
                raise ValueError("Identity coverage mismatch")
            summary = dict(saved, genus=genus, group=group, groups={g: len(k) for g, k in groups.items()},
                           scope=scope, computed=computed - from_blocks, reused=reused + from_blocks, expected=expected, block_hits=from_blocks,
                           remaining=expected - computed - reused, time_limit=stopped,
                           skipped=len(entries) - sum(map(len, groups.values())),
                           local_cache_hits=matrix.hits if matrix is not None else 0)
            (report / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
            if digest(repo.root / "candidates" / genus / "state.json") != saved["state_sha256"]:
                raise ValueError("Candidate changed during identity calculation. Retry.")
            if output.exists() or output.is_symlink():
                raise ValueError("Identity report destination changed")
            book.install()
            report.rename(output)
    return summary
