import json

from scanellome_db.candidate_pages import render_review


def render(records, **kwargs):
    raw = json.dumps({"records": dict(enumerate(records))}).encode()
    bundle = {"state": {"generation": 7}, "files": {"review.json": raw}}
    return render_review("Betatorquevirus", bundle, **kwargs)


def held(accession, **changes):
    return dict({"accession": accession, "status": "open", "kinds": ["orf1"],
                 "reasons": ["multiple_species"], "sequence_file": "sequences/a.fasta"}, **changes)


def test_paired_3seq_results_and_tree_links():
    case = held("AA100001", recombination={
        "status": "signal", "signal_scope": "within_species", "p_adjusted_screen": "4.56e-10",
        "batch_size": 9, "triplets_skipped": 0, "triplets_tested": 23, "alpha_panel": 0.005,
        "version": "1.9.1", "species": ["Test-a", "Test-b%27"],
    })
    records = [held("AA100001", kinds=["download"]), case, held("AA100002", reasons=["no_hit"])]
    page = render(records, no_hits=["AA100002"], multiple_species=["AA100001"])
    assert '2 distinct accessions in open review' in page
    assert page.count('id="AA100001"') == 1
    assert page.count('../betatorquevirus-whole.html?multiple_species=AA100001') == 1
    assert page.count('../betatorquevirus-whole.html?no_hit=AA100002') == 1
    assert 'Extracted ORF1' in page and 'Downloaded sequence' in page
    summary = page.split('<summary', 1)[1].split('</summary>')[0]
    assert all(value in summary for value in ('Mosaic signal', 'Adjusted p', '4.56e-10', 'Within species'))
    assert 'Triplets skipped</dt><dd>0</dd>' in page
    assert 'Triplets tested</dt><dd>23</dd>' in page
    assert '1.9.1' in page and 'Test-b%27' in page
    assert '?multiple_species=' not in render(records)


def test_review_history_and_older_reports():
    records = [held("AA100001", status="rejected"), held("AA100003", status="superseded"),
               held("AA100001", recombination={"status": "incomplete", "species": ["<unsafe>"]}),
               held("AA100002", recombination={"status": "no_signal", "p_adjusted_screen": ""})]
    page = render(records, multiple_species=["AA100001", "AA100003"])
    assert page.count('id="AA100001"') == 1
    assert page.count('?multiple_species=') == 1
    assert 'Incomplete analysis' in page and 'No signal detected' in page
    assert 'Adjusted p' not in page and 'Triplets tested' not in page
    assert '&lt;unsafe&gt;' in page and '<unsafe>' not in page
    # The board permits only the fixed, hash-pinned inline filter script.
    import base64
    import hashlib
    assert page.count('<script') == page.count('</script>') == 1
    script = page.split('<script>', 1)[1].split('</script>', 1)[0].encode()
    assert ('script-src \'sha256-' + base64.b64encode(hashlib.sha256(script).digest()).decode() + "\'") in page
    assert 'AA100001' not in script.decode()
    active, history = page.split('<tbody class="history">')
    assert 'id="AA100001"' in active and 'History <b>2</b>' in active
    assert 'rejected' in history and 'superseded' in history and '?multiple_species=' not in history


def test_categories_and_paired_decisions_are_read_only():
    records = [
        held("AA100001", reasons=["other_genus"], registry_status_at_hold="deferred"),
        held("AA100002", reasons=["no_complete_ORF"], registry_status_at_hold="processed", kinds=["download"]),
        held("AA100003", reasons=["no_complete_ORF"], registry_status_at_hold="review"),
        held("AA100004", reasons=["other_genus", "reference_review=XX123456"], registry_status_at_hold="deferred"),
        held("AA100005", reasons=["other_genus=Gammatorquevirus"], registry_status_at_hold="deferred"),
        held("AA100006", reasons=["candidate_qc:possible_frameshift", "missing_ictv_status"]),
        held("AA100007", status="validated", reasons=["ictv_conflict"]),
    ]
    page = render(records)
    assert 'Open <b>6</b>' in page and 'History <b>1</b>' in page
    assert page.count('data-kind="review"') == 3 and page.count('data-kind="queue"') == 2
    assert page.count('data-kind="processed"') == 1
    assert "Next update - Unclassified" in page and "Next update - Gammatorquevirus" in page
    assert "Possible frameshift" in page and "missing_ictv_status" in page
    assert page.index('id="AA100006"') < page.index('id="AA100001"') < page.index('id="AA100002"')
    assert 'data-acc="AA100002" data-status="open"' in page


def test_approved_start_requires_matching_original():
    from scanellome_db.review_board import approved_start
    entry = held("AA100003", status="superseded", sequence_sha256="aa",
                 resolution={"request_id": "request", "action": "revise_start"})
    record = dict(status="accepted", request_id="request", original_sha256="aa", start_nt=16)
    review = {"start_revisions": {"AA100003": [record]}}
    assert approved_start(review, entry) == 16
    record["status"] = "pending"
    assert approved_start(review, entry) is None
    record.update(status="accepted", original_sha256="bb")
    assert approved_start(review, entry) is None


def test_labels_cannot_change_the_script_or_make_active_links():
    attack = '</script><script>alert(123)</script><img onerror="alert(1)">@@CURRENT@@'
    page = render([held(attack, reasons=[attack], recombination={"species": [attack]})])
    assert page.count("<script>") == page.count("</script>") == 1
    logo = '<img alt="" src="../../blue.png">'
    assert page.count(logo) == 1 and '<img' not in page.replace(logo, '') and '&lt;img' in page
    assert "alert(123)" not in page.split("<script>", 1)[1]
    assert "nuccore/" not in page.split("<script>", 1)[0] and "@@CURRENT@@" in page
    assert 'Open <b>0</b>' in render([]) and 'History <b>0</b>' in render([])


def test_current_orf1_download_uses_verified_snapshot():
    import base64
    import hashlib
    import re
    from scanellome_db.review_board import current_versions

    raw = b">AA100004,GENUS=Test\nACG\nTAA\n"
    source = {"all_sequences.fasta": raw}
    bundle = {"files": source, "state": {"all_sequences_sha256": hashlib.sha256(raw).hexdigest()}}
    change = dict(status="accepted", request_id="abc", revised_sha256=hashlib.sha256(b"ACGTAA").hexdigest())
    ledger = {"start_revisions": {"AA100004": [change]}}
    html = current_versions(ledger, bundle)["AA100004", "abc"]
    assert base64.b64decode(re.search('base64,([^"]+)', html)[1]) == b">AA100004,GENUS=Test\nACGTAA\n"
    source["all_sequences.fasta"] += b"\n"
    assert current_versions(ledger, bundle) == {}
    source["all_sequences.fasta"] = raw
    change["revised_sha256"] = "0" * 64
    assert current_versions(ledger, bundle) == {}


def test_listing_refresh_and_review_use_the_catalogue_header():
    from scanellome_db.candidate_pages import _refresh_listing_header

    content = '<h1>Candidates</h1><a href="sample/review.html">Review</a>'
    before = '<nav aria-label="Database"></nav>' + content + '</html>'
    listing = _refresh_listing_header(before)
    assert content in listing and listing == _refresh_listing_header(listing)
    for document, root in ((listing, '../'), (render([]), '../../')):
        assert '<div>SCANellome <span>Database</span></div>' in document
        assert f'<img alt="" src="{root}blue.png">' in document
        assert f'<a href="{root}index.html">Published databases</a>' in document
        assert 'href="https://github.com/Laubscher/Anelloviruses"' in document
        assert 'href="https://laubscher.github.io/Anelloviruses/SCANellome.html"' in document
        assert "img-src 'self'" in document
        assert '@@' not in document
