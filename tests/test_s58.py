import csv
import json
import random

import numpy as np
import pytest

from seqhesion import s58
from seqhesion.fasta import write_fasta

rng = random.Random(3)
P = ''.join(rng.choice('ACGT') for _ in range(158))
SWAP = {'A': 'C', 'C': 'G', 'G': 'T', 'T': 'A'}


def edit(seq, *at):
    s = list(seq)
    for i in at:
        s[i] = SWAP[s[i]]
    return ''.join(s)


Q = edit(P, *range(10, 130, 12))                                 # 10 edits from P
ODD = edit(P, *range(5, 155, 6))                                 # far from both
# units 0-3 (P) and 4, 5 (Q) joined at 0.6; 6-8 (Q) are a group of their own; all meet at 1.5
JOINS = [[0, 1, 0.1, 2], [4, 5, 0.1, 2], [6, 7, 0.1, 2], [9, 2, 0.2, 3], [11, 8, 0.2, 3], [12, 3, 0.25, 4], [14, 10, 0.6, 6], [15, 13, 1.5, 9]]
GROUP = [0] * 6 + [1] * 3
UNITS = [P, edit(P, 3), P, edit(P, 7), Q, edit(Q, 3), Q, edit(Q, 150), Q]


def run_check(units, joins=JOINS, group=GROUP, level=0.75):
    types = sorted({u for u in units if u})
    of = np.array([types.index(u) if u else -1 for u in units])
    return s58.check(s58.distances(types, 2), of, joins, group, level)[:2]


def test_units_moved_together_are_reported_as_one_side():
    rows, tested = run_check(UNITS)
    assert [(sorted(r['side']), r['nearer'], r['outside']) for r in rows] == [([4, 5], 9.5, 0.5)]
    assert rows[0]['group_units'] == 6 and rows[0]['in_unit'] < 4 and rows[0]['out_unit'] >= 6
    # of the first group: 0, 1, {0,1}, 2, {0,1,2} (just half), 3, 4, 5 and {4,5}, not {0,1,2,3}; of the second: 6, 7, 8, not {6,7}
    assert tested == 9 + 3


def test_a_side_in_its_place_is_not_reported():
    assert run_check([P, edit(P, 3), P, edit(P, 7), P, edit(P, 5), Q, Q, Q])[0] == []


def test_a_58s_unlike_any_other_reports_neither_it_nor_the_rest():
    joins = [[0, 1, 0.1, 2], [6, 2, 0.2, 3], [3, 4, 0.1, 2], [7, 5, 0.5, 4], [9, 8, 1.5, 6]]
    rows, tested = run_check([P, P, edit(P, 3), P, P, ODD], joins, [0, 0, 0, 1, 1, 0])
    assert rows == [] and tested > 0


def test_units_alone_or_without_a_58s_are_left_out():
    units = list(UNITS)
    units[5] = None
    rows, _ = run_check(units)
    assert [(sorted(r['side']), r['unit']) for r in rows] == [([4], 4), ([4, 5], 4)]
    assert run_check(UNITS, [[0, 1, None, 2]], [-1] * 9) == ([], 0)


def test_only_joins_up_to_the_level_count():
    assert run_check(UNITS, level=0.5, group=[0] * 4 + [2] * 2 + [1] * 3)[0] == []


def test_distances_are_capped():
    E = s58.distances([P, Q, 'A' * 158], 2)
    assert E[0, 1] == E[1, 0] == 10 and E[0, 2] == s58.FAR + 1 and not E.diagonal().any()


def corpus(path):
    """A corpus layer over UNITS with two tips per unit, and the intake behind it."""
    (path / 'intake').mkdir(parents=True)
    tips, unit_of, seqs, rows = [], [], {}, []
    for u, s in enumerate(UNITS):
        for k in range(2):
            t = f'u{u}k{k}'
            tips.append(t)
            unit_of.append(u)
            seqs[t] = 'A' * (20 + k) + s + 'C' * 30
            rows.append({'seq_id': f'i{t}', 'class': 'full', 'tip': t, 'ITS1': 20 + k, '5.8S': 158})
    write_fasta(path / 'intake' / 'full.derep.fasta', seqs)
    classes(path, rows)
    json.dump({'tips': tips, 'unit_of_tip': unit_of, 'component_of_tip': [f'c{u}' for u in unit_of]}, open(path / 'units.json', 'w'))
    json.dump({'corpus': {'intake': str(path / 'intake')}, 'shards': {}}, open(path / 'manifest.json', 'w'))
    levels = [{'level': 0.6, 'unit_group': GROUP}, {'level': 0.75, 'unit_group': GROUP}]
    json.dump({'unit_of_tip': unit_of, 'linkage': JOINS, 'levels': levels}, open(path / 'layer.json', 'w'))
    return rows


def classes(path, rows):
    with open(path / 'intake' / 'classes.tsv', 'w', newline='') as f:
        w = csv.DictWriter(f, ('seq_id', 'class', 'tip', 'ITS1', '5.8S'), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def test_run_reports_a_side_once_and_touches_nothing(tmp_path):
    corpus(tmp_path / 'c')
    before = {p: p.read_bytes() for p in tmp_path.rglob('*') if p.is_file()}
    rows = s58.run(tmp_path / 'out', tmp_path / 'c', procs=2, log=lambda *_: None)
    r, = rows                                                     # found at 0.6 too, reported at 0.75
    assert (r['level'], r['units'], r['tips'], r['group_units']) == (0.75, 2, 4, 6)
    assert r['tip'][:2] in ('u4', 'u5') and r['nearest_inside'][:2] in ('u0', 'u1', 'u2', 'u3') and r['nearest_outside'][:2] in ('u6', 'u7', 'u8')
    assert all(p.read_bytes() == b for p, b in before.items())
    table = list(csv.DictReader(open(tmp_path / 'out' / 's58.tsv'), delimiter='\t'))
    assert len(table) == 1 and tuple(table[0]) == s58.COLUMNS and table[0]['nearer'] == '9.5'
    assert json.load(open(tmp_path / 'out' / 'summary.json'))['levels']['0.6']['reported'] == 1


def test_repeats_is_the_share_of_pairs_kept_together():
    group = np.array([0, 0, 1, 0, 1, -1, -1])
    assert s58.repeats([0, 1], [2, 3], group) == 0.5              # 0-3 and 1-3 of four pairs
    assert s58.repeats([0], [1, 3], group) == 1 and s58.repeats([5], [6], group) == 0          # two units alone are not together


@pytest.mark.parametrize('theirs, share, others', [(GROUP, 1, 11), ([0] * 4 + [1] * 5, 0, 8), ([0, 0, 2, 2, 0, 0, 1, 1, 1], .5, 9)])
def test_a_second_plan_says_which_joins_repeat(tmp_path, theirs, share, others):
    corpus(tmp_path / 'a')
    corpus(tmp_path / 'b')
    layer = json.load(open(tmp_path / 'b' / 'layer.json'))
    json.dump(layer | {'levels': [{'level': lv, 'unit_group': theirs} for lv in (0.6, 0.75)]}, open(tmp_path / 'b' / 'layer.json', 'w'))
    alone, = s58.run(tmp_path / 'one', tmp_path / 'a', procs=2, log=lambda *_: None)
    r, = s58.run(tmp_path / 'two', tmp_path / 'a', procs=2, log=lambda *_: None, second_dir=tmp_path / 'b')
    assert r['repeats'] == share and r['height'] == 0.6
    assert alone['repeats'] == '' and {**alone, 'repeats': share} == r             # it adds a column and changes no row
    level = json.load(open(tmp_path / 'two' / 'summary.json'))['levels']['0.75']
    assert (level['sides'], level['reported'], level['reported_repeat'], level['others_repeat']) == (12, 1, int(share >= .5), others)
    assert 'others_repeat' not in json.load(open(tmp_path / 'one' / 'summary.json'))['levels']['0.75']


def test_a_second_plan_must_have_the_same_units_and_levels(tmp_path):
    corpus(tmp_path / 'a')
    corpus(tmp_path / 'b')
    layer, units = (json.load(open(tmp_path / 'b' / f)) for f in ('layer.json', 'units.json'))
    json.dump(layer | {'levels': layer['levels'][:1]}, open(tmp_path / 'b' / 'layer.json', 'w'))
    with pytest.raises(SystemExit, match='no level'):
        s58.run(tmp_path / 'out', tmp_path / 'a', log=lambda *_: None, second_dir=tmp_path / 'b')
    json.dump(units | {'tips': units['tips'][::-1]}, open(tmp_path / 'b' / 'units.json', 'w'))
    with pytest.raises(SystemExit, match='not a second plan'):
        s58.run(tmp_path / 'out', tmp_path / 'a', log=lambda *_: None, second_dir=tmp_path / 'b')


def test_a_unit_speaks_with_the_58s_most_of_its_inputs_have(tmp_path):
    rows = corpus(tmp_path)
    units = json.load(open(tmp_path / 'units.json'))
    assert [x[0] for x in s58.unit_s58(units, tmp_path / 'intake')] == UNITS
    its2 = [{'seq_id': 'x', 'class': 'its2', 'tip': '', 'ITS1': '', '5.8S': 80}]
    one = [r | {'tip': 'u0k1', 'ITS1': 22} for r in rows if r['tip'] == 'u0k1'] * 3        # three inputs, cut one base later
    classes(tmp_path, rows + one + its2)
    s, tip = s58.unit_s58(units, tmp_path / 'intake')[0]
    assert s == P[1:] + 'C' and tip == 'u0k1'


def test_run_refuses_what_does_not_belong_together(tmp_path):
    corpus(tmp_path)
    layer = json.load(open(tmp_path / 'layer.json'))
    json.dump(layer | {'unit_of_tip': layer['unit_of_tip'][::-1]}, open(tmp_path / 'layer.json', 'w'))
    with pytest.raises(SystemExit, match='not built from this'):
        s58.run(tmp_path / 'out', tmp_path, log=lambda *_: None)
    write_fasta(tmp_path / 'intake' / 'full.derep.fasta', {'other': P})
    with pytest.raises(SystemExit, match='wrong intake'):
        s58.unit_s58(json.load(open(tmp_path / 'units.json')), tmp_path / 'intake')
