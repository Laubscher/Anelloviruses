from pathlib import Path
import json
import pytest
from scanellome_db.align import Comparator, METHOD
from scanellome_db.unclassified_evidence import aligned_pair, annotate
from test_group_ui import run_js

@pytest.mark.parametrize("flip", [True, False])
def test_trace_matches_stored_nt_and_terminal_stop(flip):
    q, r = "ATGAAACCCGGGTGA", "ATGAAAGGGTAA"
    if flip:
        q, r = r, q
    cmp = Comparator()
    ident, matches, length = cmp.compare(q, r)
    record = dict(identity=round(float(ident), 2), matches=matches, denominator=length)
    pair = aligned_pair(cmp, q, r, record)
    assert [x.replace("-", "") for x in pair["nt"]] == [q,r]
    assert all("*" not in aligned for aligned in pair["aa"])
    assert len(pair["nt"][0]) == 3 * (len(pair["aa"][0]) + 1)
    assert sum(a == b != "-" for a,b in zip(*pair["nt"])) == matches
    assert aligned_pair(cmp, q, r, dict(record, matches=matches+1)) is None


def test_species_label_preserves_hint_and_no_external_sequences():
    hint = [dict(reference="MH017546", genus="Betatorquevirus", identity=54.79),
            dict(reference="JN704611", genus="Thetatorquevirus", identity=42.59)]
    row = dict(identities=hint, token="draft", genus_hint=dict(identities=hint))
    annotate([row],lambda path:None)
    assert row["identities"][0]["species"] == "Betatorquevirus homini14"
    assert not any("alignment" in v for v in row["identities"])
    assert not any("species" in v for v in hint)
    assert row["token"] == "draft"


def test_query_projection_keeps_all_pairwise_columns():
    client = (Path(__file__).parents[1] / "scanellome_db/visualization/orf1_evidence.js").read_text()
    pairs = [["M-PT","MDPT"],["MP--T","-PQLT"],["M--PT","MLLP-"]]
    values = run_js(client + '\nconst data='+json.dumps(pairs)+
                    ';console.log(JSON.stringify(orf1Evidence.project(data.map(aa=>({alignment:{aa}})), "aa")));')
    for index, pair in enumerate(pairs,1):
        columns = [(a,b) for a,b in zip(values[0],values[index]) if (a,b)!=("-","-")]
        assert ["".join(s) for s in zip(*columns)] == pair

@pytest.mark.parametrize("flip", [True, False])
def test_direct_and_legacy_counts_are_not_interchangeable(flip):
    q, r = "ATGCAAGGGTAA", "ATGACAGGGTAA"
    if flip:
        q, r = r, q
    cmp = Comparator()
    direct = dict(identity_method=METHOD["revision"], identity=84.62, matches=11, denominator=13)
    legacy = dict(identity=83.33, matches=10, denominator=12)
    pair = aligned_pair(cmp, q, r, direct)
    assert [s.replace("-", "") for s in pair["nt"]] == [q, r]
    assert len(pair["nt"][0]) == 13
    assert len(aligned_pair(cmp, q, r, legacy)["nt"][0]) == 12
    assert aligned_pair(cmp, q, r, dict(legacy, identity_method=METHOD["revision"])) is None
    assert aligned_pair(cmp, q, r, dict(direct, identity_method="future")) is None
