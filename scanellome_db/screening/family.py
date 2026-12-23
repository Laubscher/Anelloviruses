"""Route new GenBank records during a family-wide candidate collection.

A checksummed table records the host evidence and per-record length rules. A
pending observation is available for review without automatic admission.
"""

from collections import Counter
import csv

from ..config import UNCLASSIFIED
from ..mirror import checkpoint, classify, tree_evidence, verify
from ..mirror_catalog import isolation_reason
from ..core import accession, digest, write_tsv
from .external_fasta import ExternalSurvey, verify_external
from .hosts import Host, HostResolver
from .survey import minimum

COLUMNS = ("source_genus", "accession", "reported_genus", "host", "normalized_host",
           "host_class", "host_evidence", "lemur", "minimum_nt", "minimum_reason",
           "decision", "reason")
REPORT = "family_survey.tsv"


class FamilyAudit:
    def __init__(self, client, info, root, needed):
        self.evidence = tree_evidence(root, (key for group in needed.values() for key in group))
        self.resolver = HostResolver(client)
        self.retries = set(info["genus_queue"]) | set(info["retry_no_hit"])
        legacy = info["searches"].get(UNCLASSIFIED, {}).get("legacy", {})
        self.legacy = {accession(key) for key in legacy.get("ids", ())}
        self.rows = []
        self.external = ExternalSurvey()

    def select(self, genus, ids, taxonomy, records, hosts, ledger):
        minima = {}
        for key in ids:
            acc = accession(key)
            raw_host, reported = taxonomy[key]
            # Preserve the submitted lineage separately from the query that found it.
            isolated = isolation_reason(key, reported, genus)
            placement = self.evidence[0].get(key, ("", ""))
            _, _, scope, status, _, _ = classify(key, reported, genus, placement)
            if status == "Conflict":
                isolated = "discordant_taxonomy"
            elif scope == "external" and not isolated:
                isolated = "external_tree_proposal"
            host = self.resolver.resolve(raw_host)
            length, rule = minimum(reported or genus, host)
            if isolated:
                decision, reason = "PENDING", isolated
                if reported == "Chitorquevirus" or acc == "MF187212":
                    reason = "catalogue_review:Chitorquevirus"
            elif acc in self.retries:
                # Existing review and reassessment queues retain their original route.
                if not records[key]:
                    raise ValueError("Queued record has no GenBank sequence: " + key)
                decision, reason = "RETRY", "existing_queue"
            elif not records[key]:
                decision, reason = "PENDING", "missing_sequence"
            elif genus != UNCLASSIFIED:
                decision, reason = "NAMED", "catalogue_genus"
            elif scope == "catalogue" and host.kind != "primate":
                # Surface even a discordant host to human review, without admission.
                decision, reason = "PENDING", "catalogue_genus_review"
            elif acc in self.legacy and host.evidence == "missing":
                # Preserve text-only primate hits for ordinary classification.
                # A missing host still fails the verified host-code check.
                decision, reason = "LEGACY", "unverified_host"
                hosts[key] = ""
            elif host.kind == "primate":
                decision, reason = "KEEP", "primate"
            else:
                decision, reason = "PENDING", "unresolved_taxonomy"
            self.rows.append((genus, key, reported, raw_host, host.normalized, host.kind, host.evidence,
                              int(host.lemur), length, rule, decision, reason))
            if decision == "PENDING":
                ledger.append((genus, key, "skipped", "survey_pending:" + reason))
                continue
            if host.kind == "primate" and host.normalized:
                hosts[key] = host.normalized
            minima[acc] = length
        return minima

    def save(self, output, info):
        path = output / REPORT
        write_tsv(path, COLUMNS, self.rows)
        info["family_survey_sha256"] = digest(path)
        info["family_counts"] = dict(Counter(row[-2] for row in self.rows))
        checkpoint(output, info, self.evidence)
        self.external.save(output, info, self.rows, self.evidence[0])
        from .host_review import save
        save(output, info, self.external.host_review)
        print("Family inventory -", info["family_counts"], flush=True)


def checked_pending(folder, raw, annotations, root):
    """Verify decisions and minima on each runner without another host lookup."""
    path = folder / REPORT
    if (path.is_symlink() or not path.is_file()
            or digest(path) != raw.get("family_survey_sha256")):
        raise ValueError("Missing or changed family survey")
    verify(folder, raw)
    verify_external(folder, raw)
    from .host_review import checked
    checked(folder, raw)
    with path.open(newline="") as stream:
        placements, _ = tree_evidence(root, (row["accession"] for row in csv.DictReader(stream, delimiter="\t")))
    pending = {g: {} for g in raw["genera"]}
    minima = {g: {} for g in raw["genera"]}
    seen = set()
    with path.open(newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        if tuple(next(reader, [])) != COLUMNS:
            raise ValueError("Invalid family survey columns")
        for genus, key, reported, _, _, _, _, lemur, length, rule, decision, reason in reader:
            acc = accession(key)
            if genus not in minima or acc in seen or lemur not in {"0", "1"}:
                raise ValueError("Invalid family survey accession: " + key)
            seen.add(acc)
            isolated = isolation_reason(key, reported, genus)
            if key in placements:
                _, _, scope, status, _, _ = classify(key, reported, genus, placements[key])
                isolated = isolated or scope == "external" or status == "Conflict"
            if isolated and decision != "PENDING":
                raise ValueError("External or conflicting family survey entry: " + key)
            if decision == "PENDING":
                queued = acc in raw["genus_queue"] or acc in raw["retry_no_hit"]
                if key in annotations[genus] or (queued and not isolated):
                    raise ValueError("Pending record entered the processing pipeline: " + key)
                pending[genus][key] = "survey_pending:" + reason
            elif decision in {"KEEP", "NAMED", "LEGACY", "RETRY"} and key in annotations[genus]:
                expected, expected_rule = minimum(reported or genus, Host(lemur=lemur == "1"))
                if length != str(expected) or rule != expected_rule:
                    raise ValueError("Inconsistent family survey minimum: " + key)
                minima[genus][acc] = expected
            else:
                raise ValueError("Invalid family survey decision: " + key)
    for genus, expected in minima.items():
        declared = raw["files"][genus].get("minimum_by_accession")
        if (declared != expected or set(map(accession, annotations[genus])) != expected.keys()
                or any(type(n) is not int for n in declared.values())):
            raise ValueError("Changed family survey minima for " + genus)
    return pending
