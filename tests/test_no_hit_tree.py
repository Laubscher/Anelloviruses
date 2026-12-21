import json
from copy import deepcopy

from scanellome_db import candidate_state as state, group_check as check
from scanellome_db.candidate_pages import tree_inputs
from scanellome_db.visualization import candidate, dual_inference
from test_candidate_pages import GENUS, make_plan, pages, payload
from test_group_check import three_groups, example, mock_results

ACC = 'ZZ909001'
SEQ = 'ATGGGATAA'


def fixture():
    bundle, supplied = three_groups()
    files = bundle['files']
    review = state.empty_review(GENUS)
    for kind, seq in [('download', 'AAA' + SEQ), ('orf1', SEQ)]:
        state.observe_review(review, files, accession=ACC, sequence=seq, reasons=['no_hit'], kind=kind, origin='test')
    files['review.json'] = state.json_bytes(review)
    files['review.tsv'] = state.review_table(review)
    bundle['state'].update(review_sha256=state.sha(files['review.json']), review_tsv_sha256=state.sha(files['review.tsv']))
    bundle['state']['counts']['open_review'] = 2
    files['state.json'] = state.json_bytes(bundle['state'])
    bundle['state_sha256'] = state.sha(files['state.json'])
    return bundle, supplied


def test_publication_uses_same_extra_input_without_new_representatives(monkeypatch, pages):
    bundle, supplied = fixture()
    records, desc = tree_inputs(GENUS, bundle)
    old = deepcopy(bundle)
    seqs = {k: v[0] for k, v in records.items()}
    original, combined = check.canonical_fasta(seqs), check.canonical_fasta(seqs | {ACC: SEQ})
    labels = {k: dict(group='A', species='toy') for k in records}
    report = dict(ready=True, groups=desc['groups'], scope='candidate_sequences', provenance=dict(candidate_tree=desc))
    monkeypatch.setattr(state, "load_candidate", lambda *a: bundle)
    monkeypatch.setattr(candidate, "_inspect", lambda *a, **kw: (report, (original, labels, {}, {})))
    stale = supplied["group_review"]
    calls = []

    def run(folder, threads, translation):
        assert (folder / 'input.fa').read_bytes() == combined
        assert translation == 'protein-x'
        calls.append(True)
        nt = stale["newick"].replace(")0.98:", ")85/95:").replace(
            "XY100002:0.2", f"(XY100002:0.1,{ACC}:0.2)88/92:0.1")
        mock_results(folder, nt, nt.replace("88/92", "82/94"))

    monkeypatch.setattr(dual_inference, 'infer_pair', run)
    raw = check.compute('.', '.', GENUS, stale, 2)
    assert check.compute('.', '.', GENUS, raw, 2) == raw and len(calls) == 1
    assert check.assess(GENUS, records, desc, raw)['status'] == 'unavailable'
    assert check.assess(GENUS, records, desc, stale, {ACC: SEQ})['status'] == 'unavailable'
    result = make_plan(pages, bundle, dict(supplied, group_review=raw))
    whole = payload(result["candidates/alphatorquevirus-whole.html"])["sets"][GENUS.lower()]
    assert whole["newick"] == raw["newick"] and whole["aa_newick"] == raw["aa_newick"]
    assert whole["iqtree"] == raw["iqtree"]
    assert whole["n"] == 5 and whole["r"] == 3 and whole["preview"]["candidates"] == 4
    assert 'Unassigned' not in whole["species"] and ACC not in whole['proposed_metadata']
    assert whole['curation_context']['no_hits'] == {ACC: state.review_key(ACC, SEQ)}
    assert ACC not in whole['curation_context']['eligible']
    assert whole['curation_context']['no_hit_groups']['A'] == '1'
    assert 'no_hits' not in payload(result['candidates/alphatorquevirus-a.html'])['sets'][GENUS.lower()]['curation_context']
    link = ('../alphatorquevirus-whole.html?no_hit=' + ACC).encode()
    assert result['candidates/alphatorquevirus/review.html'].count(link) == 1
    assert link not in make_plan(pages, bundle, supplied)['candidates/alphatorquevirus/review.html']
    assert old == bundle


def test_unassigned_leaf_is_not_a_group_signal():
    records, descriptor, raw, _ = example()
    previous = check.assess(GENUS, records, descriptor, raw)
    assert previous['flags']
    updated = raw['newick'].replace('PX1', '(PX1,' + ACC + ')')
    data = check.canonical_fasta({k: v[0] for k,v in records.items()} | {ACC: SEQ})
    new = dict(input_sha256=check.fingerprint(GENUS, data), newick=updated, tree_sha256=state.sha(updated.encode()))
    report = check.assess(GENUS, records, descriptor, new, {ACC: SEQ})
    assert report['newick'] == updated and report['flags'] == previous['flags']
    assert report['groups'] == previous['groups']


def test_download_and_orf_share_one_review_row_only_for_the_same_decision():
    from scanellome_db.candidate_pages import render_review
    bundle, _ = fixture()
    doc = render_review(GENUS, bundle, [ACC])
    assert doc.count('<tr>') == 2
    assert doc.count("?no_hit=" + ACC) == 1
    assert doc.count("Extracted ORF1 (9 nt)") == doc.count("Downloaded sequence (12 nt)") == 1
    assert doc.index("Extracted ORF1 (9 nt)") < doc.index("Downloaded sequence (12 nt)")
    review = json.loads(bundle["files"]["review.json"])
    next(iter(review["records"].values()))["status"] = "rejected"
    bundle["files"]["review.json"] = state.json_bytes(review)
    assert render_review(GENUS, bundle).count("<tr>") == 3
