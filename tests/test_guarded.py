import json
import random

import numpy as np
import pytest

from seqhesion import corpus
from seqhesion.coassoc import UNJOINED, guarded_average_linkage, observed_average_linkage


def link(pairs, n, min_votes=3):
    i, j, d, v = zip(*pairs)
    return guarded_average_linkage(i, j, d, v, min_votes, n)


def test_thin_pairs_do_not_make_a_join():
    Z, obs, _, votes = link([(0, 1, 0.1, 2)], 2)
    assert Z[0, 2] == UNJOINED and obs[0] == 0 and votes[0] == 0


def test_thin_pairs_do_not_lower_a_join():
    # 0-1 join; 2 meets 0 on a thick pair at 0.6 and 1 on a one-vote pair at 0.1
    Z, obs, _, votes = link([(0, 1, 0.05, 9), (0, 2, 0.6, 5), (1, 2, 0.1, 1)], 3)
    assert Z[1, 2] == 0.6 and obs[1] == 2 and votes[1] == 6


def test_thin_pairs_raise_a_join_by_their_votes():
    # one thick pair at 0.4 against a one-vote pair at 1.0 (weight 1/3) and a two-vote pair at 1.0 (2/3)
    base = [(0, 1, 0.05, 9), (0, 2, 0.06, 9), (1, 2, 0.05, 9), (0, 3, 0.4, 3)]
    assert link(base, 4)[0][2, 2] == 0.4
    assert np.isclose(link(base + [(1, 3, 1.0, 1)], 4)[0][2, 2], (0.4 + 1 / 3) / (4 / 3))
    assert np.isclose(link(base + [(1, 3, 1.0, 1), (2, 3, 1.0, 2)], 4)[0][2, 2], 0.7)


def test_with_every_pair_thick_it_is_ordinary_average_linkage():
    rng = np.random.default_rng(0)
    i, j = np.triu_indices(40, 1)
    keep = rng.random(len(i)) < 0.4
    i, j, d, v = i[keep], j[keep], rng.random(keep.sum()), rng.integers(3, 20, keep.sum())
    a, b = observed_average_linkage(i, j, d, 40, v), guarded_average_linkage(i, j, d, v, 3, 40)
    assert np.array_equal(a[0][:, [0, 1, 3]], b[0][:, [0, 1, 3]]) and np.allclose(a[0][:, 2], b[0][:, 2])
    assert all(np.array_equal(x, y) for x, y in zip(a[1:], b[1:]))


def test_heights_never_fall_and_input_order_does_not_matter():
    rng = np.random.default_rng(2)
    i, j = np.triu_indices(50, 1)
    d, v = rng.random(len(i)), rng.integers(1, 7, len(i))
    Z = guarded_average_linkage(i, j, d, v, 3, 50)[0]
    assert np.all(np.diff(Z[:, 2]) >= 0)
    o = rng.permutation(len(i))
    assert np.array_equal(Z, guarded_average_linkage(i[o], j[o], d[o], v[o], 3, 50)[0])


def test_contested_verdicts():
    # units 0-3 are a group at 0.5; 4, 5, 6 and 7 are alone. 4: a thick pair says join, thin ones say no;
    # 5: only a thin pair says join; 6: everything says no; 7: thick and thin both far
    U, L = 8, 0.5
    pairs = {(0, 4): (0.4, 3), (1, 4): (1.2, 2), (2, 4): (1.2, 1), (0, 5): (0.3, 1), (0, 6): (0.9, 8), (3, 7): (0.8, 9), (2, 7): (0.7, 1)}
    k = np.array(sorted(a * U + b for a, b in pairs))
    m, c = (np.array([pairs[int(x) // U, int(x) % U][z] for x in k]) for z in (0, 1))
    group = [0, 0, 0, 0, -1, -1, -1, -1]
    got = corpus.contested([(L, group)], k, m, c, U)
    assert [(x[1], x[2]) for x in got] == [([0, 1, 2, 3], [4]), ([0, 1, 2, 3], [5])]
    assert got[0][3] == [2 * U + 4, 1 * U + 4, 0 * U + 4]                 # fewest votes first
    assert corpus.contested([(L, group), (0.6, group)], k, m, c, U)[:2] == got    # once, at its lowest level
    assert corpus.contested([(L, [0, 0, 0, 0, 0, 0, -1, -1])], k, m, c, U) == []


def test_verify_refuses_a_stale_layer(tmp_path):
    json.dump({'shards': {'c0.0000': {}, 'v1.0000': {'verify_round': 1}}}, open(tmp_path / 'manifest.json', 'w'))
    json.dump({'units': 3, 'tree_scales': [1.0]}, open(tmp_path / 'layer.json', 'w'))
    with pytest.raises(SystemExit, match='corpus-layer first'):
        corpus.verify(tmp_path, 2)


def test_a_round_uses_the_room_in_its_shards_for_more_thin_pairs():
    U = 400
    # one verdict between a group of 3 and one of 200: 600 cross pairs, all thin but the last 100
    A, B = [0, 1, 2], list(range(3, 203))
    keys = [a * U + b for b in B for a in A]
    votes = {k: 1 if n < 500 else 5 for n, k in enumerate(keys)}
    got = corpus.verify_targets([(0.75, A, B, keys)], votes, U, random.Random(0), room=130)
    units = {x for k in got for x in (k // U, k % U)}
    assert len(units) == 130 and len(got) == 3 * 127 and all(votes[k] < 3 for k in got)
    # many verdicts: four pairs each, as many shards as they need, nothing added
    many = [(0.5, [2 * n], [2 * n + 1, 2 * n + 200 + 1], []) for n in range(90)]
    assert len(corpus.verify_targets(many, {}, U, random.Random(0), room=130)) == 180
