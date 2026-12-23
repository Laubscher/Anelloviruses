import hashlib
import json

import pytest

from scanellome_db import nt_matrices as nt, nt_store as blocks
from scanellome_db.config import GENERA
from scanellome_db.nt_direct import measure

GENUS = GENERA['beta']


def digest(seq):
    return hashlib.sha256(seq.encode('ascii')).hexdigest()


def seed(tmp_path):
    rows = {'A1': 'ATGCAAGGGTAA', 'B1': 'ATGACAGGGTAA', 'C1': 'ATGRRAGGGTAA'}
    data, count = nt.build(rows, blocks.GroupStore(tmp_path, GENUS), 'A')
    assert count == 3
    folder = tmp_path / 'identities_nt' / GENUS
    folder.mkdir(parents=True)
    blocks.write_index(folder, GENUS, {'A': blocks.write_block(folder, 'A', rows, data)})
    return rows, data, folder


def test_block_reuse_canonical_and_hash_sensitive(tmp_path):
    rows, data, _ = seed(tmp_path)
    store = blocks.GroupStore(tmp_path, GENUS)
    a, b = rows['A1'], rows['B1']
    assert store.lookup('B1', 'A1', digest(b), digest(a)) == measure(a, b) == (11, 13)
    assert store.lookup('A1', 'B1', digest(b), digest(b)) is None
    assert store.lookup('A1', 'X1', digest(a), digest(b)) is None
    assert nt.build(rows, store, 'A') == (data, 0)
    expanded = dict(sorted({**rows, 'AB1': 'ATGTCTGGGTAA'}.items()))
    changed = dict(expanded, A1='ATGACCGGGTAA')
    for new, fresh in [(expanded, 3), (changed, 5)]:
        result, number = nt.build(new, store, 'A')
        assert number == fresh
        assert nt.build(new, store, 'A', rebuild=True) == (result, 6)


def test_incompatible_method_and_corrupt_matrix_are_never_reused(tmp_path):
    _, _, folder = seed(tmp_path)
    (folder / 'A.ntz').write_bytes(b'broken')
    with pytest.raises(ValueError):
        blocks.GroupStore(tmp_path, GENUS).data('A')
    index = folder / 'index.json'
    original = json.loads(index.read_bytes())
    original['method']['revision'] = 'other'
    index.write_text(json.dumps(original))
    assert not blocks.GroupStore(tmp_path, GENUS).blocks


def test_strict_representative_alerts_and_unordered_offsets():
    rows = dict.fromkeys(['A1', 'B1', 'C1', 'X1'])
    data = bytearray(blocks.PAIR.size * 6)
    for i, (m, n) in enumerate([(95, 100), (96, 100), (100, 100), (93, 100), (99, 100), (99, 100)]):
        blocks.PAIR.pack_into(data, blocks.PAIR.size * i, m, n)
    assert list(nt.alerts(rows, {'A1', 'B1', 'C1'}, data)) == [('A1', 'C1', 96, 100, '96.000000')]
    assert blocks.offset(4, 3, 1) == 4 * blocks.PAIR.size
    with pytest.raises(ValueError):
        blocks.offset(4, 1, 1)


def test_scopes_separate_named_groups_from_unassigned_and_include_missing_leaders():
    def tip(key, group):
        return (f'>{key},GENUS={GENUS},GROUP={group},SPECIES=s,GENOTYPE=n/a,HOST=n/a,ICTV=True\nATGCAATAA\n').encode()
    files = {'all_sequences.fasta': tip('A1', 'A') + tip('A2', 'A') + tip('B1', 'B') + tip('N1', 'n/a'),
             'representatives.fasta': tip('A1', 'A') + tip('C1', 'C')}
    groups = blocks.scopes(GENUS, files)
    assert {k: set(v) for k, v in groups.items()} == {'A': {'A1', 'A2'}, 'B': {'B1'}, 'C': {'C1'}}
    files['representatives.fasta'] = tip('A1', 'B')
    with pytest.raises(ValueError):
        blocks.scopes(GENUS, files)
