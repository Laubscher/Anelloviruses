"""Review observations and available decisions for a candidate snapshot."""

import base64
from collections import Counter
import hashlib
from html import escape
import json
from pathlib import Path
import re

from .config import GENERA
from .core import records as fasta_records
from .species_numbering import provisional_label
from .unclassified_view import genus_hint_text


TITLES = {
    "ready_for_validation": "Ready for validation",
    "recheck_assignment_changed": "Assignment needs review",
    "recheck_unresolved": "Checks incomplete",
    "multiple_species": "Multiple species",
    "no_hit": "No species match",
    "no_complete_ORF": "No complete ORF1",
    "short_n_terminus": "Short N-terminus",
    "long_n_terminus": "Long N-terminus",
    "long_c_terminus": "Long C-terminus",
    "short_c_terminus": "Short C-terminus",
    "possible_frameshift": "Possible frameshift",
    "possible_internal_stop": "Possible internal stop",
    "invalid_orf": "Invalid ORF1",
    "orf1_frame": "ORF1 reading frame",
    "start_no_complete_atg": "No complete ORF1 with an ATG start",
    "start_assignment_changed": "Species assignment changed after start correction",
    "start_quality_failed": "Revised ORF1 needs review",
    "partial_orf1_both": "Partial ORF1 - both ends",
    "partial_orf1_3prime": "Partial ORF1 - 3′ end",
    "partial_orf1_5prime": "Partial ORF1 - 5′ end",
    "ictv_conflict": "ICTV conflict",
    "missing_ictv_status": "Missing ICTV status",
    "start_revision_original": "Original ORF1 start",
    "ambiguity_over_0.5pct": "Ambiguity above 0.5%",
    "unresolved_NNN": "Unresolved NNN",
}
BADGES = {"review": "Review", "queue": "Queued", "processed": "Processed",
          "validated": "Validated", "monitored": "Monitored", "rejected": "Excluded", "superseded": "Replaced"}


def label(code):
    if code.startswith(("reference_review=", "group_reference_review=")):
        label = "Group reference flagged" if code.startswith("group_") else "Species reference flagged"
        return label + " - " + code.split("=", 1)[1].replace(",", ", ")
    if code.split("=")[0] == "other_genus":
        return "Other genus"
    short = code.split(":")[-1].strip()
    return TITLES.get(short, code.replace("_", " ").capitalize())


def queue_target(entry):
    reasons = entry["reasons"]
    if entry.get("registry_status_at_hold") != "deferred" or len(reasons) != 1:
        return None
    if reasons == ["other_genus"]:
        return "Unclassified"
    dest = reasons[0].removeprefix("other_genus=")
    if reasons[0].startswith("other_genus=") and dest in GENERA.values():
        return dest
    return None


def category(entry):
    if entry["status"] != "open":
        return entry["status"]
    if entry.get("registry_status_at_hold") == "processed" and entry["reasons"] == ["no_complete_ORF"]:
        return "processed"
    return "queue" if queue_target(entry) else "review"


def approved_start(review, entry):
    resolution = entry.get("resolution", {})
    if entry["status"] != "superseded" or resolution.get("action") != "revise_start":
        return None
    for change in review.get("start_revisions", {}).get(entry["accession"], []):
        if (change.get("status") == "accepted" and change.get("request_id")
                and change["request_id"] == resolution.get("request_id")
                and change.get("original_sha256") == entry.get("sequence_sha256")
                and type(change.get("start_nt")) is int and change["start_nt"] > 1):
            return change["start_nt"]
    return None


def current_versions(review, bundle):
    """Expose an accepted counterpart only when it matches the same snapshot."""
    revisions = {a: list(history) for a, history in review.get("start_revisions", {}).items()}
    for row in review.get("records", {}).values():
        item = row.get("resolution", {})
        if (row.get("status") == "superseded" and item.get("action") == "correct_orf1"
                and item.get("accession") == row["accession"] and "orf1" in row.get("kinds", [])):
            revisions.setdefault(row["accession"], []).append(dict(item, status="accepted"))
    raw = bundle["files"].get("all_sequences.fasta")
    if not revisions or not raw or hashlib.sha256(raw).hexdigest() != bundle["state"].get("all_sequences_sha256"):
        return {}
    result = {}
    for header, sequence in fasta_records(raw.decode()):
        acc = header.split(",")[0]
        if acc not in revisions or not re.fullmatch(r"[A-Za-z0-9_.-]+", acc):
            continue
        digest = hashlib.sha256(sequence.encode()).hexdigest()
        for item in revisions[acc]:
            request = item.get("request_id")
            if request and item.get("status") == "accepted" and digest == item.get("revised_sha256"):
                data = base64.b64encode(f">{header}\n{sequence}\n".encode()).decode()
                result[acc, request] = (f'<a download="{acc}_current_ORF1.fasta" '
                                        f'href="data:text/plain;base64,{data}">Current ORF1 ({len(sequence):,} nt)</a>')
    return result


def row_note(review, entry, bucket):
    start = approved_start(review, entry)
    if start:
        return f"Start accepted at nt {start} - {start - 1} nt trimmed"
    decision = entry.get("resolution", {})
    if decision.get("action") == "correct_orf1" and bucket == "superseded":
        return "ORF1 corrected"
    if decision.get("action") == "genus_transfer":
        return "Transferred to " + str(decision.get("target_genus") or "another genus")
    if bucket == "queue":
        return "Next update - " + queue_target(entry)
    if bucket == "processed":
        return "Source retained"
    if bucket == "review" and entry.get("registry_status_at_hold") == "integrated":
        return "Already integrated when flagged"
    if bucket == "review" and len(entry["reasons"]) == 1 and entry["reasons"][0].startswith(
            ("reference_review=", "group_reference_review=")):
        return "Assignment on hold. This warning concerns the reference sequence."
    if bucket == "review" and len(entry["reasons"]) > 1:
        return "All flags in details"
    return ""


def paired_rows(review):
    grouped = {}
    for key, row in sorted(review["records"].items()):
        identity = (row["accession"], row["status"], tuple(row["reasons"]),
                    json.dumps(row.get("resolution"), sort_keys=True), category(row))
        grouped.setdefault(identity, []).append((key, row))
    for identity in sorted(grouped):
        records = grouped[identity]
        kinds = {tuple(item[1].get("kinds", ())): item for item in records}
        if (len(records) == 2 and set(kinds) == {("download",), ("orf1",)}
                and not kinds[("download",)][1].get("recombination")):
            yield [kinds[("orf1",)], kinds[("download",)]]
        else:
            for item in records:
                yield [item]


def reason_text(row):
    # A historical reason is not necessarily the current cause of a hold.
    return list(dict.fromkeys(label(s) for r in row["reasons"] for s in r.split("+"))) or ["Unspecified"]


def reference_alerts(genus, decisions):
    """Render accepted warnings separately from the actionable observation table."""
    items = []
    for acc, item in sorted(decisions.items()):
        if item["genus"] != genus or item["accession"] != acc or item["decision"] != "accepted":
            continue
        reason = escape(label(item["reason"]))
        species = escape(item["ictv_species"])
        explanation = escape(item["justification"])
        identity = escape(item["sequence_sha256"])
        name = escape(acc)
        if re.fullmatch(r"[A-Za-z0-9_.-]+", acc):
            name = (f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{name}" '
                    f'target="_blank" rel="noopener noreferrer">{name}</a>')
        items.append(f'<li><strong>{name}</strong> - <i>{species}</i>'
                     f'<p><b>{reason}</b> — {explanation}</p>'
                     f'<small>ORF1 SHA-256 <code>{identity}</code></small></li>')
    if not items:
        return ""
    return ('<details id="referenceAlerts"><summary>Reference alerts '
            f'<span>{len(items)} accepted</span></summary>'
            '<p>Informational only. Each decision covers one warning on the exact ICTV exemplar sequence. '
            'Other warnings still require review.</p><ul>' + "".join(items) + '</ul></details>')


def start_alerts(genus, alerts, current):
    """Keep start advisories separate from observations that require a decision."""
    if not alerts:
        return "", {}
    items, choices = [], {}
    tree = re.compile(r"\.\./" + re.escape(genus.lower()) + r"(?:-[a-z]+)?\.html\?start_alert=([A-Za-z0-9_.-]+)")
    for acc, row in sorted(alerts.items()):
        name = escape(acc)
        href = row.get("href", "")
        match = tree.fullmatch(href) if current and href else None
        if match and match[1] == acc:
            action = (f'<a href="{escape(href)}" aria-label="Edit ORF1 start for {name}" '
                      'target="_blank" rel="noopener noreferrer">'
                      'Edit ORF1 start</a>')
        else:
            action = '<span>Tree editor unavailable</span>'
        group = row.get("group")
        group_label = f'<span>Group {escape(group)}</span>' if group and group != "NA" else ""
        species = escape(row["species"].replace("_", " ").replace("%", "/"))
        options = row.get("options", [])
        digest = row.get("sequence_sha256", "")
        picker = ""
        if current and options and re.fullmatch("[a-f0-9]{64}", digest):
            choices[acc] = dict(sequence_sha256=digest, positions=[o["start_nt"] for o in options])
            labels = []
            for o in options:
                nt = o["start_nt"]
                labels.append(f'<option value="{nt}">NT {nt} - AA {(nt-1)//3+1} - '
                              f'{escape(o["codon"])} - {escape(o["preview"])}</option>')
            picker = (f'<select class="startChoice" hidden disabled autocomplete="off" '
                      f'data-acc="{name}" aria-label="New ORF1 start for {name}">'
                      '<option value="">Keep current start</option>' + "".join(labels) + '</select>')
        rep = '<span class="badge">Representative</span>' if row.get("representative") else ""
        items.append(f'<li><strong>{name}</strong><code>{escape(row["codon"])}</code>'
                     f'{group_label}<i>{species}</i>{rep}{picker}{action}</li>')
    controls = """
    <div id="startBatch" hidden>
      <div class="confirmActions">
        <strong id="startCount" aria-live="polite"></strong>
        <button id="clearStarts" type="button">Clear choices</button>
        <button id="loginStarts" type="button">Connect GitHub</button>
        <button id="submitStarts" type="button" disabled>Submit start corrections</button>
      </div>
      <label id="startAgreement" hidden><input type="checkbox" id="agreeStarts" autocomplete="off">
        Temporarily withdraw the selected candidates and recheck the revised ORF1s in the next update.</label>
      <p id="startBatchMsg" role="status"></p>
    </div>""" if choices else ""
    html = ('<details id="startAlerts" open><summary>ORF1 start alerts '
            f'<span>{len(items):,}</span></summary>'
            '<p>These start codons are not listed for their species. '
            'Candidates stay eligible and these alerts do not block publication.</p>'
            '<ul>' + "".join(items) + '</ul>' + controls + '</details>')
    return html, choices


def render(genus, bundle, no_hits, multiple_species, fasta_link, screen, header, assignments=None):
    from .review_reasons import previous_reasons
    from .review_recheck import normalized_bundle

    outdated = bundle.get("review_outdated", False)
    if outdated:
        bundle = dict(bundle, state_sha256="")
        assignments = {}
    else:
        bundle = normalized_bundle(bundle, bundle.get("review_registry"))
    assignments = assignments or {}
    assignable = set(assignments.get("cases", {})) | set(assignments.get("no_hits", {}).values())
    review = json.loads(bundle["files"]["review.json"])
    valid = {"no_hit": set(no_hits), "multiple_species": set(multiple_species)}
    from .review_alignment import comparisons
    from .review_edit import ReviewLookup, eligible_corrections
    from .review_validation import eligible_validations

    from .review_profile import profiles

    pairs = list(paired_rows(review))
    context = profiles(genus, bundle, pairs)
    monitored = {watch["review_id"]: watch for acc, watch in review.get("monitored", {}).items()
                 if isinstance(watch, dict) and isinstance(watch.get("review_id"), str)
                 and review["records"].get(watch["review_id"], {}).get("accession") == acc
                 and review["records"][watch["review_id"]]["status"] == "validated"
                 and acc not in review.get("withdrawn", {})}
    pending = [(key, row) for key, row in review["records"].items()
               if (category(row) == "review" or key in monitored) and "orf1" in row.get("kinds", [])]
    alignments = comparisons(genus, bundle, pending)
    state_hash = bundle.get("state_sha256", "")
    current_state = re.fullmatch("[a-f0-9]{64}", state_hash)
    lookup = ReviewLookup(bundle)
    removable = lookup.removals(genus) if current_state else {}
    approvals = eligible_validations(genus, bundle, lookup) if current_state else {}
    host_rows = bundle.get("review_lookup", {}).get("HOST", ())
    codes = Counter(row[0] for row in host_rows if len(row) == 2)
    names = Counter(row[1] for row in host_rows if len(row) == 2)
    hosts = sorted(row[1] for row in host_rows if len(row) == 2 and codes[row[0]] == names[row[1]] == 1
                   and re.fullmatch(r"[A-Za-z0-9_-]+", row[0]) and row[1] != "NA"
                   and re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,127}", row[1]))
    editable = eligible_corrections(genus, bundle, bool(hosts), lookup) if removable or assignable else {}
    needs_host = {key for key, acc in (approvals | editable).items() if lookup.needs_host(acc)}
    if hosts and needs_host:
        assignments = {**assignments, "edit_hosts": hosts}
    snapshot = bundle["files"].get("tree_snapshot.json", b"")
    reps = set()
    if snapshot and hashlib.sha256(snapshot).hexdigest() == bundle["state"].get("tree_snapshot_sha256"):
        reps = set(json.loads(snapshot).get("representatives", []))
    priority = {"review": 0, "queue": 1, "processed": 2, "superseded": 3, "validated": 4, "rejected": 5}
    by_acc = {}
    for pair in pairs:
        row = pair[0][1]
        if row["status"] == "open":
            by_acc.setdefault(row["accession"], set()).add(category(row))

    counts = Counter(reason_text(p[0][1])[0] for p in pairs if p[0][1]["status"] == "open")
    current = current_versions(review, bundle)

    def order(pair):
        key, entry = pair[0]
        if key in monitored:
            return (-1 if monitored[key].get("attention") else 2, 0, "Monitored", False, entry["accession"])
        cat = category(entry)
        if entry["status"] == "open" and len(by_acc[entry["accession"]]) > 1:
            cat = "review"
        return (priority.get(cat, 6), -counts[reason_text(entry)[0]] if cat == "review" else 0, reason_text(entry)[0],
                entry.get("recombination", {}).get("status") != "signal", entry["accession"])

    rows = {"open": [], "history": []}
    ids = {"open": set(), "history": set()}
    anchors = set()
    drafts = False
    for pair in sorted(pairs, key=order):
        key, entry = pair[0]
        acc, status = entry["accession"], entry["status"]
        kind = category(entry)
        watch = monitored.get(key)
        tab = "open" if status == "open" or watch else "history"
        if watch:
            kind = "monitored"
        elif (status == "validated" and entry.get("sequence_sha256")
              and review.get("withdrawn", {}).get(acc, {}).get("sequence_sha256") == entry["sequence_sha256"]):
            kind = "rejected"
        elif status == "open" and len(by_acc[acc]) > 1:
            kind = "review"
        ids[tab].add(acc)
        result = entry.get("recombination", {})
        names = [watch["species"]] if watch else result.get("species", [])
        check = entry.get("recheck", {})
        if not names and check.get("species"):
            names = [check["species"]]
        if not names and alignments.get(key, {}).get("species"):
            names = [alignments[key]["species"]]
        profile = context[key]
        if not names and profile.get("species"):
            names = [profile["species"]]
        reasons = entry["reasons"]
        reason = reasons[0] if len(reasons) == 1 else None
        anchor = f' id="{escape(acc)}"' if acc not in anchors and re.fullmatch(r"[A-Za-z0-9_.-]+", acc) else ""
        anchors.add(acc)
        name = escape(acc)
        linked = (status == "open" and acc in valid.get(reason, ()) and "orf1" in entry.get("kinds", [])
                  and re.fullmatch(r"[A-Za-z0-9_.-]+", acc))
        if linked:
            name = (f'<a class="tree" title="Locate in full tree" '
                    f'href="../{genus.lower()}-whole.html?{reason}={name}">{name}</a>')
        if not linked:
            name = f'<span class="accessionText">{name}</span>'
        labels = reason_text(entry)
        note = row_note(review, entry, kind)
        text = " - ".join(labels)
        links = "<br>".join(fasta_link(r, bundle["files"].get(r["sequence_file"]))
                            for _, r in pair if len(pair) == 1 or not r.get("metadata_only"))
        decision = entry.get("resolution", {})
        target = str(decision.get("species", "")).split("/")
        provisional = (kind == "validated" and reason == "no_hit" and decision.get("action") == "release"
                       and len(target) == 3 and provisional_label(genus, target[0], target[1]))
        pending_species = (kind == "review" and reason == "no_hit" and not decision
                           and any("orf1" in item.get("kinds", ()) for _, item in pair))
        if pending_species:
            names = ["Unclassified"]
            note = "Species pending manual validation. Rechecked on the next update."
            # paired_rows always puts the ORF1 before the downloaded record.
            placement = genus_hint_text(entry.get("genus_hint"))
            if placement:
                note = placement + " Species pending manual validation."
        if provisional:
            names = [target[1]]
            text = "Species pending manual classification"
            note = "ORF1 accepted for publication. Not used as a classification reference."
        corrected = status == "superseded" and decision.get("action") == "correct_orf1"
        if reason == "start_revision_original" or corrected:
            links = '<span class="archived">Previous version</span>' + links
            if approved_start(review, entry) or corrected:
                partner = current.get((acc, decision.get("request_id")))
                if partner:
                    links = partner + links
        species = "<br>".join(escape(s.removeprefix(genus + "-").replace("%", "/")) for s in names)
        codes = "; ".join(reasons)
        prior = "; ".join(previous_reasons(entry))
        details = []
        if prior:
            details.append("<span>Previous reasons</span><code>" + escape(prior) + "</code>")
        if watch:
            text = "New alternatives" if watch.get("attention") else "Watching for alternatives"
            options = watch.get("alternatives", [])
            note = ", ".join(options[:3]) + (f" +{len(options)-3}" if len(options) > 3 else "")
            if options:
                details.append("<span>Alternatives to compare</span><code>" + escape(", ".join(options)) + "</code>")
        if key in approvals and key in needs_host:
            details.append("<span>Host</span><code>Choose a verified host at validation</code>")
        if check.get("reference"):
            details.append("<span>Reference</span><code>" + escape(check["reference"]) + "</code>")
        if check.get("issue"):
            details.append("<span>Last check</span><code>" + escape(check["issue"]) + "</code>")
        if corrected and decision.get("note"):
            details.append("<span>Correction</span><code>" + escape(str(decision["note"])) + "</code>")
        if linked:
            details.append("<span>Full tree</span><code>Shown for review - assignment pending</code>")
        elif key in removable:
            details.append("<span>Full tree</span><code>Held outside the tree</code>")
            if key not in editable:
                details.append("<span>Editing unavailable</span><code>A verified host is required</code>")
        for uid, record in pair:
            label_kind = "ORF1" if "orf1" in record.get("kinds", []) else "Source"
            if re.fullmatch("[a-f0-9]{64}", uid):
                details.append(f'<span>{label_kind} review ID</span><code>{uid}</code>')
        if entry.get("registry_status_at_hold"):
            details.append("<span>Registry at hold</span><code>" +
                           escape(entry["registry_status_at_hold"]) + "</code>")
        if re.fullmatch(r"[A-Za-z0-9_.-]+", acc):
            details.append(f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{escape(acc)}" '
                           f'target="_blank" rel="noopener noreferrer">GenBank</a>')
        heading = "Reasons at validation" if watch else "Active reasons" if status == "open" else "Reasons at closure"
        status_label = "excluded" if kind == "rejected" else status
        if status == "validated" and kind == "rejected":
            details.append("<span>History</span><code>Validated, then excluded</code>")
        shown = "None - awaiting validation" if status == "open" and reason == "ready_for_validation" else codes
        facts = (f'<span>{heading}</span><code>{escape(shown)}</code>'
                 f'<span>Observation status</span><code>{escape(status_label)}</code>' + "".join(details))
        attrs = dict(acc=acc, status=status, kind=kind, reason=text, codes=codes, signal=result.get("status", ""),
                     species=", ".join(names), adjusted=result.get("p_adjusted_screen", "") or "",
                     ids="; ".join(k for k, _ in pair))
        attrs["profile"] = json.dumps(profile, separators=(",", ":"))
        tools = ""
        if prior:
            attrs["previous"] = prior
        if watch:
            attrs["attention"] = "true" if watch.get("attention") else "false"
            attrs["alternatives"] = ", ".join(watch.get("alternatives", []))
        if approvals.get(key) == acc and (hosts or key not in needs_host):
            attrs["accept"] = key
            if key in needs_host:
                attrs["needs_host"] = "true"
            if watch:
                attrs["withdraw"] = "true"
        if key in assignable:
            attrs.update(assignment=key, tree="true")
        if acc in reps:
            attrs["rep"] = "true"
            if any(r.startswith("candidate_tree:") for r in reasons):
                attrs["omitted"] = "true"
        view = alignments.get(key)
        if view is not None:
            attrs["alignment"] = json.dumps(view, separators=(",", ":"))
            tools += '<button type="button" class="compare ui">AA / NT alignment</button>'
            peptide = view["rows"][0]["aligned"].replace("-", "")
            stops = peptide[:-1].count("*") if view["terminal"] else peptide.count("*")
            notes = []
            if view["tail"]:
                notes.append(f'{view["length"]:,} nt - incomplete final codon')
            if stops:
                notes.append(f'{stops} internal stop' + ("s" if stops != 1 else ""))
            if acc in reps:
                notes.insert(0, "Current representative")
            if (not watch and acc not in reps and (view["tail"] or stops)
                    and reason in {"terminal_qc:invalid_orf", "candidate_tree:orf1_frame"}):
                attrs["hold"] = "true"
            if notes:
                note = " - ".join([*notes, *([note] if (watch or pending_species) and note else [])])
        draft = bool(view and not watch and key not in removable and key not in assignable
                     and re.fullmatch("[a-f0-9]{64}", state_hash)
                     and any(r == "missing_ictv_status" or r.startswith("reference_review=") for r in reasons))
        if draft or ((key in removable or key in assignable) and editable.get(key) == acc):
            source = bundle["files"][entry["sequence_file"]]
            if key in needs_host:
                attrs["needs_host"] = "true"
            attrs["original"] = fasta_records(source.decode())[0][1]
            attrs["digest"] = entry["sequence_sha256"]
            if draft:
                drafts = True
                attrs["draft"] = key
            tools += '<button type="button" class="edit ui">' + ("Edit draft" if draft else "Edit ORF1") + '</button>'
        if removable.get(key) == acc or attrs.get("withdraw"):
            tools += '<button type="button" class="remove ui">Exclude</button>'
        if removable.get(key) == acc:
            attrs["remove"] = key
            if acc not in reps:
                name = (f'<input class="pick ui" type="checkbox" aria-label="Select {escape(acc)} for exclusion" '
                        f'autocomplete="off">{name}')
        data = " ".join(f'data-{k}="{escape(str(v))}"' for k, v in attrs.items())
        badge = escape(BADGES.get(kind, kind.capitalize()))
        if provisional or pending_species:
            badge = "Unclassified"
        color = kind if kind in BADGES else "other"
        if attrs.get("hold"):
            color, badge = "hold", "QC hold"
        rows[tab].append(
            f'<tr><th scope="row" data-label="Accession"{anchor} {data}>{name}'
            f'<button type="button" class="inspect ui" aria-label="Details for {escape(acc)}">Details</button><div class="rowTools">{tools}</div></th>'
            f'<td data-label="Status"><span class="badge {color}">{badge}</span></td>'
            f'<td data-label="Reason"><b>{escape(text)}</b>'
            + (f'<small>{escape(note)}</small>' if note else "") +
            f'<div class="facts">{facts}</div></td>'
            f'<td data-label="Species">{species}</td>'
            f'<td data-label="3SEQ">{screen(result)}</td>'
            f'<td data-label="FASTA">{links}</td></tr>')
    # The only executable script is static. All candidate data is escaped HTML.
    template = Path(__file__).with_name("review_board.html").read_text(encoding="utf-8")
    scripts = Path(__file__).parent / "visualization"
    client = ""
    version = bundle["state"].get("target_version", "")
    actions = removable or assignable or approvals or (current_state and version and ids["open"])
    alerts, choices = "", {}
    if not outdated:
        alerts, choices = start_alerts(genus, bundle.get("start_alerts", {}), current_state)
        alerts += reference_alerts(genus, bundle.get("accepted_references", {}))
    if choices:
        assignments = {**assignments, "start_choices": choices}
        actions = True
    if actions or drafts:
        client = "\n".join((scripts / filename).read_text(encoding="utf-8") for filename in
                           ("github_auth.js", "annotation_client.js", "curation_client.js"))
    client += "\n" + (scripts / "review_ignored.js").read_text(encoding="utf-8")
    template = template.replace("@@CLIENT@@", client)
    program = template.split("<script>", 1)[1].split("</script>", 1)[0]
    policy_hash = base64.b64encode(hashlib.sha256(program.encode()).digest()).decode()
    parts = dict(DIGEST=state_hash if actions else "", VERSION=escape(version),
                 ALERTS=alerts, SYNC="" if outdated else "hidden",
                 ASSIGN=escape(json.dumps(assignments, separators=(",", ":"))), SITESTYLE=header[0], SITEHEADER=header[1], HASH=policy_hash, GENUS=escape(genus), GENERATION=str(int(bundle["state"]["generation"])),
                 OPEN=str(len(ids["open"])), HISTORY=str(len(ids["history"])),
                 CURRENT="".join(rows["open"]), PREVIOUS="".join(rows["history"]))
    return re.sub(r"@@([A-Z]+)@@", lambda m: parts[m[1]], template)
