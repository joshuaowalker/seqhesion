import numpy as np
import pytest

from seqhesion import coassoc, sparse


def votes(true, scale, holds, noise=0.0, seed=0):
    """(K, V, T): tree t sees the pairs of its units at scale[t] x their true distance."""
    rng = np.random.default_rng(seed)
    n = len(true)
    rows = [(a * n + b, true[a, b] * scale[t] * np.exp(noise * rng.normal()), t)
            for t, us in enumerate(holds) for a in us for b in us if a < b]
    K, V, T = (np.array(x) for x in zip(*sorted(rows)))
    return K, V, T.astype(np.int32)


@pytest.fixture
def world():
    rng = np.random.default_rng(1)
    x = rng.random((30, 3))
    true = np.sqrt(((x[:, None] - x[None]) ** 2).sum(-1)) + 0.05
    holds = [sorted(rng.choice(30, 15, replace=False).tolist()) for _ in range(25)]
    return true, np.exp(rng.normal(0, 0.3, 25)), holds


def test_scales_are_recovered(world):
    true, scale, holds = world
    K, V, T = votes(true, scale, holds, noise=0.1)
    got = coassoc.tree_scales(K, V, T, [10 ** 6] * 25)
    d = np.log(got) - np.log(scale)
    assert np.abs(d - d.mean()).max() < 0.06


def test_equal_scales_change_nothing(world):
    true, _, holds = world
    K, V, T = votes(true, np.ones(25), holds)
    assert np.allclose(coassoc.tree_scales(K, V, T, [10 ** 6] * 25), 1.0, atol=1e-6)


def test_a_tree_sharing_no_pair_stays_on_the_common_scale():
    # trees 0 and 1 share pair 0-1 (tree 1 at twice the distance); tree 2 alone holds pair 2-3
    n = 4
    K, V, T = np.array([1, 1, 2 * n + 3]), np.array([0.2, 0.4, 0.9]), np.array([0, 1, 2], np.int32)
    s = coassoc.tree_scales(K, V, T, [500] * 3)
    assert s[2] == 1.0 and s[1] > 1 > s[0] and np.isclose(s[0] * s[1], 1.0)
    assert np.allclose(coassoc.tree_scales(np.zeros(0, int), np.zeros(0), np.zeros(0, int), [500] * 3), 1.0)


def test_votes_below_resolution_do_not_set_the_scale():
    # a zero join level is "indistinguishable", not an infinitely small scale
    K, V, T = np.array([1, 1, 2, 2]), np.array([0.0, 0.001, 0.4, 0.4]), np.array([0, 1, 0, 1], np.int32)
    assert np.allclose(coassoc.tree_scales(K, V, T, [500, 500]), 1.0)


def test_a_narrow_tree_agrees_with_the_others_once_rescaled():
    # the same tree, measured by nine trees and by a tenth that compresses everything fourfold
    wide = '((a:0.1,b:0.1):0.3,(c:0.4,d:0.4):0.1,(e:0.2,f:0.3):0.2);\n'
    narrow = '((a:0.025,b:0.025):0.075,(c:0.1,d:0.1):0.025,(e:0.05,f:0.075):0.05);\n'
    unit, tips = np.arange(6), list('abcdef')
    cd = 2 * 6 + 3
    UK, UV, s = sparse.unit_pairs([wide] * 9 + [narrow], [10 ** 6] * 10, tips, unit, procs=1)
    assert s is None and np.isclose(UV[UK == cd].min(), 0.2) and np.isclose(UV[UK == cd].max(), 0.8)
    UK, UV, s = sparse.unit_pairs([wide] * 9 + [narrow], [10 ** 6] * 10, tips, unit, procs=1, rescale=True)
    v = UV[UK == cd]
    assert v.max() / v.min() < 1.15 and s.argmin() == 9 and 3.5 < s[0] / s[9] < 4.01


def test_the_votes_do_not_depend_on_the_workers():
    lines = ['((a:0.1,b:0.1):0.3,(c:0.4,d:0.4):0.1);\n', '((a:0.2,b:0.1):0.3,c:0.5);\n'] * 20
    index = {t: i for i, t in enumerate('abcd')}
    one, four = (coassoc.tree_votes(lines, [500] * 40, index, p) for p in (1, 4))
    assert all(np.array_equal(x, y) for x, y in zip(one, four))
    K, V = coassoc.consensus_levels(lines, [500] * 40, index, 2)[3]
    o = np.lexsort((one[1], one[0]))
    assert np.array_equal(K, one[0][o]) and np.array_equal(V, one[1][o])
