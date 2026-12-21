from html import unescape
import json

from scanellome_db.candidate_pages import _site_header
from scanellome_db.review_board import render


GENUS = "Gammatorquevirus"
HREF = "../gammatorquevirus-a.html?start_alert=PX206664"


def page(**kwargs):
    bundle = {
        "state": {"generation": 3},
        "state_sha256": "a" * 64,
        "files": {"review.json": b'{"records":{}}'},
        "start_alerts": {
            "PX206664": dict(codon="ACG", group="A", species=GENUS + "_homidi1", href=HREF),
            "PV861390": dict(codon="ACG", group="B", species=GENUS + "_homidi28", href=""),
        },
    }
    bundle.update(kwargs)
    return render(GENUS, bundle, (), (), None, None, _site_header(review=True))


def test_start_alerts_are_visible_with_no_holds_and_leave_queue_counts_unchanged():
    html = page()
    assert '<details id="startAlerts" open><summary>ORF1 start alerts <span>2</span>' in html
    assert 'Open <b>0</b>' in html and 'History <b>0</b>' in html
    assert 'Candidates stay eligible' in html and 'do not block publication' in html
    assert html.count('<code>ACG</code>') == 2
    assert 'Group B' in html and 'Gammatorquevirus homidi28' in html and 'PV861390' in html
    assert html.count(f'href="{HREF}"') == 1 and 'Tree editor unavailable' in html
    assert 'data-acc=' not in html and 'PX206664' not in html.split("<script>")[1]
    assert 'id="startAlerts"' not in page(start_alerts={})
    assert 'id="startBatch"' not in html


def test_start_alerts_respect_stale_state_and_only_link_to_the_matching_editor():
    assert 'id="startAlerts"' not in page(review_outdated=True)
    assert HREF not in page(state_sha256="")
    for href in ("javascript:alert(1)", HREF.replace("PX206664", "PV861390")):
        html = page(start_alerts={"PX206664": dict(codon="ACG", species="<unsafe>", href=href)})
        assert "&lt;unsafe&gt;" in html and href not in html


def test_start_batch_requires_explicit_choices_even_with_no_other_reviews():
    alerts = {
        "PX206664": dict(codon="ACG", group="A", species=GENUS + "_homidi1", href=HREF,
                         representative=True, sequence_sha256="c" * 64,
                         options=[dict(start_nt=43, codon="ATG", preview="MPF<unsafe>")]),
        "PV861390": dict(codon="ACG", group="B", species=GENUS + "_homidi28",
                         sequence_sha256="d" * 64,
                         options=[dict(start_nt=19, codon="ATG", preview="MPFY")]),
    }
    html = page(start_alerts=alerts)
    context = json.loads(unescape(html.split('data-assign="', 1)[1].split('"', 1)[0]))
    assert context["start_choices"] == {
        "PX206664": {"sequence_sha256": "c" * 64, "positions": [43]},
        "PV861390": {"sequence_sha256": "d" * 64, "positions": [19]},
    }
    assert 'Open <b>0</b>' in html and 'id="startBatch"' in html
    assert html.count('<option value="">Keep current start</option>') == 2
    assert "NT 43 - AA 15 - ATG - MPF&lt;unsafe&gt;" in html
    assert "NT 19 - AA 7 - ATG - MPFY" in html
    assert 'id="submitStarts" type="button" disabled' in html
    assert 'data-digest="' + "a" * 64 + '"' in html
    assert 'id="startBatch"' not in page(start_alerts=alerts, state_sha256="")
    assert 'id="startBatch"' not in page(start_alerts=alerts, review_outdated=True)
