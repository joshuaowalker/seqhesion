import csv
import json
import random
import shutil

import numpy as np
import pytest

from seqhesion import bridges, coassoc, tools
from seqhesion.fasta import write_fasta


def pairs(groups, extra=(), far=()):
    """(i, j, level) with every pair inside a group at 0.01, `extra` pairs as given, `far` (group, group) at 0.8."""
    d = {(a, b): 0.01 for g in groups for a in g for b in g if a < b}
    d.update({(a, b): 0.8 for g, h in far for a in g for b in h})
    d.update({(min(a, b), max(a, b)): v for a, b, v in extra})
    k = sorted(d)
    return np.array([a for a, _ in k]), np.array([b for _, b in k]), np.array([d[x] for x in k])


A, B, c = list(range(5)), list(range(5, 9)), 9
near_c = [(c, x, 0.02) for x in A + B]


def test_a_tip_that_alone_links_two_crowds_is_a_suspect():
    assert set(bridges.suspects(*pairs([A, B], near_c), 10)) == {c}                        # A and B never compared
    assert set(bridges.suspects(*pairs([A, B], near_c, far=[(A, B)]), 10)) == {c}          # compared, and far apart


def test_one_other_link_between_the_crowds_clears_it():
    assert bridges.suspects(*pairs([A, B], near_c + [(0, 5, 0.15)]), 10) == {}
    assert bridges.suspects(*pairs([A, B], near_c + [(0, 5, 0.25)]), 10) == {c: (0.05, 0.2)}    # a link is <= 0.2 there


def test_a_small_crowd_is_not_one():
    assert bridges.suspects(*pairs([A, B[:2]], [(c, x, 0.02) for x in A + B[:2]]), 10) == {}


def test_a_level_of_zero_is_a_link():
    assert bridges.suspects(*pairs([A, B], near_c + [(0, 5, 0.0)]), 10) == {}
    assert set(bridges.suspects(*pairs([A, B], [(c, x, 0.0) for x in A + B]), 10)) == {c}


def test_copies_of_a_chimera_do_not_clear_each_other():
    copies = [9, 10, 11]
    links = [(k, x, 0.02) for k in copies for x in A + B] + [(9, 10, 0.0), (9, 11, 0.0), (10, 11, 0.0)]
    assert set(bridges.suspects(*pairs([A, B], links), 12)) == set(copies)


def test_look_alikes_as_many_as_a_crowd_speak_for_the_link():
    few, many = [9, 10, 11, 12], [9, 10, 11, 12, 13]        # 3 and 4 look-alikes each, against crowds of 5 and 4
    for alike, found in ((few, set(few)), (many, set())):
        links = [(k, x, 0.02) for k in alike for x in A + B]
        assert set(bridges.suspects(*pairs([A, B, alike], links), 14)) == found


def test_a_wider_scale_finds_what_the_narrow_one_cannot():
    i, j, v = pairs([A, B], [(c, x, 0.02) for x in A] + [(c, x, 0.08) for x in B])
    assert bridges.suspects(i, j, v, 10) == {c: (0.1, 0.3)}


def test_a_second_bridge_hidden_behind_the_first():
    # d links c's crowds too, but is not close to all of c's neighbours, nor the reverse
    C, d = [11, 12, 13], 10
    i, j, v = pairs([A, B, C], near_c + [(d, x, 0.02) for x in A + C] + [(c, d, 0.03)])
    assert set(bridges.suspects(i, j, v, 14)) == {c, d}


def test_referees_leave_every_suspect_out_and_count_what_was_compared():
    copies = [9, 10]
    links = [(k, x, 0.02) for k in copies for x in A + B] + [(9, 10, 0.0), (0, 5, 0.7), (1, 6, 0.9)]
    i, j, v = pairs([A, B], links)
    tips = [f't{k}' for k in range(11)]
    rows = bridges.referees(i, j, v, 11, tips, bridges.suspects(i, j, v, 11))
    assert [r['tip'] for r in rows] == ['t9', 't10']
    for r in rows:
        x, = r['trees']
        assert sorted(x['a']) == tips[:5] and sorted(x['b']) == tips[5:9] and x['extra'] == []
        assert (x['sizes'], x['pairs'], x['compared']) == ([5, 4], 20, 2)


def test_a_suspect_whose_crowds_are_suspects_is_unsettled():
    i, j, v = pairs([A, B], near_c)
    r, = [r for r in bridges.referees(i, j, v, 10, [str(k) for k in range(10)], {c: (0.05, 0.2), 5: (0.05, 0.2), 6: (0.05, 0.2)}) if r['tip'] == '9']
    assert r['trees'] == [] and r['crowds'] == 0


def test_every_further_crowd_gets_a_tree():
    C = [10, 11, 12]
    i, j, v = pairs([A, B, C], near_c + [(c, x, 0.02) for x in C])
    r, = bridges.referees(i, j, v, 13, [str(k) for k in range(13)], bridges.suspects(i, j, v, 13))
    assert r['crowds'] == 3 and [x['sizes'] for x in r['trees']] == [[5, 4], [5, 3]]


def test_input_order_does_not_matter():
    i, j, v = pairs([A, B], near_c)
    o = np.random.default_rng(0).permutation(len(i))
    tips = [str(k) for k in range(10)]
    a, b = (bridges.referees(*x, 10, tips, bridges.suspects(*x, 10)) for x in ((i, j, v), (i[o], j[o], v[o])))
    assert a == b


def test_apart_is_the_median_level_across_the_crowds():
    line = '((a1:0.01,a2:0.01):0.2,(b1:0.01,b2:0.03):0.3,x:0.9);'
    assert np.isclose(bridges.apart(line, ['a1', 'a2'], ['b2', 'b1']), 0.9 + 0.3 + 0.03)
    assert np.isclose(bridges.apart(line, ['a1'], ['a2']), 0.02)


def test_levels_in_this_process_equal_levels_from_a_pool():
    lines = ['((a:0.1,b:0.2):0.1,(c:0.1,d:0.3):0.05);', '((a:0.1,c:0.2):0.1,(b:0.1,d:0.3):0.05);', '(a:0.1,(b:0.2,d:0.1):0.3);']
    ix = {t: k for k, t in enumerate('abcd')}
    one, two = (coassoc.consensus_levels(lines, [500] * 3, ix, p) for p in (1, 2))
    assert all(np.array_equal(x, y) for x, y in zip((*one[:3], *one[3]), (*two[:3], *two[3])))



def region(path, crowds_, joined, rng):
    """A built region made by hand: comp.fasta and two prepared shard trees, one per crowd, each also holding `joined`."""
    seqs = {t: s for g in crowds_ for t, s in g.items()} | joined
    (path / 'covers' / 'coassoc').mkdir(parents=True)
    (path / 'covers' / 'trees').mkdir()
    write_fasta(path / 'comp.fasta', seqs)
    man, lines, rows = {'scaffold': [], 'shards': {}}, [], []
    for k, g in enumerate(crowds_):
        m = [*g, *joined]
        man['shards'][f's{k}'] = {'cover': 0, 'seed': m[0], 'members': m, 'context': []}
        lines.append('(' + ','.join(f'{t}:0.01' for t in m) + ');\n')
        rows.append(f's{k}\t{len(m)}\t0\n')
        write_fasta(path / 'covers' / 'trees' / f's{k}.trim.fasta', {t: 'A' * 500 for t in m})
    json.dump(man, open(path / 'covers' / 'manifest.json', 'w'))
    for c, (l, r) in enumerate(((lines, rows), ([], []))):
        (path / 'covers' / 'coassoc' / f'cover{c}.nwk').write_text(''.join(l))
        (path / 'covers' / 'coassoc' / f'cover{c}.shards.tsv').write_text(''.join(r))


def family(prefix, root, n, k, rng):
    out = {}
    for x in range(n):
        s = list(root)
        for i in rng.sample(range(len(s)), k):
            s[i] = rng.choice([b for b in 'ACGT' if b != s[i]])
        out[f'{prefix}{x}'] = ''.join(s)
    return out


@pytest.mark.skipif(not all(shutil.which(t) for t in (tools.MAFFT, tools.TRIMAL, tools.FASTTREE)),
                    reason='needs MAFFT, trimAl and FastTree')
def test_run_tells_a_bridge_from_relatives(tmp_path):
    rng = random.Random(4)
    root = ''.join(rng.choice('ACGT') for _ in range(500))
    cousin = next(iter(family('', root, 1, 15, rng).values()))
    stranger = next(iter(family('', root, 1, 220, rng).values()))
    region(tmp_path / 'r1', [family('a', root, 6, 4, rng), family('b', stranger, 5, 4, rng)], {'chim': root[:250] + stranger[250:]}, rng)
    region(tmp_path / 'r2', [family('c', root, 6, 4, rng), family('d', cousin, 5, 4, rng)], {'real': root}, rng)
    before = {p: p.read_bytes() for p in tmp_path.rglob('*') if p.is_file()}
    rows = bridges.run(tmp_path / 'out', [tmp_path / 'r1', tmp_path / 'r2'], procs=2, log=lambda *_: None)
    assert [(r['tip'], r['component'], r['verdict'], r['compared']) for r in rows] == [('chim', 'r1', 'bridge', 0), ('real', 'r2', 'related', 0)]
    assert all(p.read_bytes() == b for p, b in before.items())                             # a report: the regions are untouched
    table = list(csv.DictReader(open(tmp_path / 'out' / 'bridges.tsv'), delimiter='\t'))
    assert [r['tip'] for r in table] == ['chim', 'real'] and list(table[0]) == list(bridges.COLUMNS)
    assert json.load(open(tmp_path / 'out' / 'summary.json'))['verdicts'] == {'bridge': 1, 'unsettled': 0, 'related': 1}


def test_run_with_nothing_to_report(tmp_path):
    rng = random.Random(1)
    region(tmp_path / 'r', [family('a', 'ACGT' * 100, 8, 3, rng)], {}, rng)
    assert bridges.run(tmp_path / 'out', [tmp_path / 'r'], procs=1, log=lambda *_: None) == []
    assert (tmp_path / 'out' / 'bridges.tsv').read_text().strip() == '\t'.join(bridges.COLUMNS)
