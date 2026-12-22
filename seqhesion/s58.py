"""Does the 5.8S agree with where the corpus levels put a group? A check on a finished corpus layer. REPORT ONLY:
nothing here changes a tree, a group or a release.

The 5.8S (about 158 bases) is too short and too conserved to build a tree from, and its rate differs so much
between lineages that a small distance does not confirm a join: two families can differ by one base, two genera of
one family by ten. But the nearest 5.8S among several thousand is nearly always from the same class, and mostly
from the same order. So the question asked is not how far, but where the nearest one is.

Every side of every join inside a corpus group is tested against that group, if it is at most half of it. For each of its units (a component's
group at 0.3, or a lone tip, with the commonest 5.8S among its tips): how many edits to the nearest 5.8S in the
rest of the group, and how many to the nearest outside the group? A side is reported when, for the median unit,
the nearest outside is NEARER edits nearer or more. Sides are tested whole because a wrong join seldom moves one
unit: units moved together find each other, and only the side as a whole has nothing near in the group. The larger
part is not tested: it would be reported whenever the smaller one has a 5.8S unlike any other.

A row is a lead, not a verdict. An unusual 5.8S (a fast lineage, a damaged copy) has no near one anywhere, and the
5.8S is part of every shard tree, so it is not independent evidence. No row says little about a join between
relatives, which the 5.8S cannot tell apart. Sides moved on purpose to another group of release 20261222.01f were
reported in 85-91% of trials for a random group and 18-28% for the most similar one; where they are, 0-2% are.

With a second plan (another draw of the corpus trees over the same units, built the same way) each row also says whether that plan
repeats the join: the share of unit pairs across it, side by rest, that are in one group there at the same level.
A lead whose join does not repeat deserves the first look. It is still not a verdict: joins near a level often
fail to repeat for that reason alone, so read it with the join's height, and against the share for the sides that
were not reported (summary.json).
"""
import collections
import csv
import json
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from .fasta import read_fasta

NEARER = 4
FAR = 25                                   # edits beyond this count as FAR + 1
REPEATS = 0.5                              # a join repeats in the second plan when this share of its pairs does
METHOD = 's58 v2 (2026-12-22)'
COLUMNS = ('level', 'nearer', 'inside', 'outside', 'units', 'tips', 'group_units', 'component', 'tip', 'nearest_inside',
           'nearest_outside', 'height', 'repeats')


def unit_s58(units, intake_dir):
    """Per unit: (its commonest 5.8S over the inputs of its tips, a tip that has it), or None. units: the
    corpus plan's units.json."""
    unit_of = dict(zip(units['tips'], units['unit_of_tip']))
    seqs = read_fasta(Path(intake_dir) / 'full.derep.fasta')
    missing = [t for t in unit_of if t not in seqs]
    if missing:
        raise SystemExit(f'{len(missing)} tips of the corpus plan are not in {intake_dir}: the wrong intake?')
    count, example = collections.defaultdict(collections.Counter), {}
    with open(Path(intake_dir) / 'classes.tsv') as f:
        for r in csv.DictReader(f, delimiter='\t'):
            u = unit_of.get(r['tip'])
            if u is None or r['class'] != 'full' or not int(r['5.8S'] or 0):
                continue
            at = int(r['ITS1'] or 0)
            s = seqs[r['tip']][at:at + int(r['5.8S'])].upper()
            count[u][s] += 1
            example[u, s] = min(example.get((u, s), r['tip']), r['tip'])
    out = []
    for u in range(max(unit_of.values()) + 1):
        best = min(count[u], key=lambda s: (-count[u][s], s)) if count[u] else None
        out.append((best, example[u, best]) if best else None)
    return out


_T = []


def _init(types):
    _T[:] = types


def _row(i):
    import edlib
    d = [edlib.align(_T[i], s, k=FAR)['editDistance'] for s in _T[:i]]
    return i, np.array([FAR + 1 if x < 0 else x for x in d], np.int16)


def distances(types, procs=8):
    """Edit distances between every two 5.8S types, FAR + 1 where larger."""
    E = np.zeros((len(types), len(types)), np.int16)
    with Pool(procs, initializer=_init, initargs=(types,)) as pool:
        for i, d in pool.imap_unordered(_row, range(len(types)), chunksize=16):
            E[i, :i] = E[:i, i] = d
    return E


def sides(linkage, n, level):
    """(units, height) for each side of every join at height <= level."""
    under = {}
    for r, (a, b, h, *_) in enumerate(linkage):
        if h is None or h > level:
            continue
        a, b = (under.get(int(x), [int(x)]) for x in (a, b))
        yield a, h
        yield b, h
        under[n + r] = a + b


def nearest(E, of, units, others):
    """For each of `units`, (edits, unit) of the nearest 5.8S among `others`. of: type per unit."""
    D = E[of[units]][:, of[others]]
    k = D.argmin(1)
    return D[np.arange(len(units)), k], others[k]


def repeats(X, rest, group):
    """The share of pairs, one unit of X and one of `rest`, that `group` (per unit, -1 for a unit alone) puts together."""
    a, b = (collections.Counter(int(g) for g in group[x] if g >= 0) for x in (X, rest))
    return sum(n * b[g] for g, n in a.items()) / (len(X) * len(rest))


def check(E, of, linkage, unit_group, level, nearer=NEARER, second=None):
    """(rows, sides tested, sides whose join repeats) at one corpus level. of: 5.8S type per unit, -1 for none;
    unit_group: the level's group per unit, -1 for a unit alone; second: the same from a second plan, or None."""
    n = len(of)
    group = np.asarray(unit_group)
    known = np.flatnonzero(of >= 0)
    members = {g: known[group[known] == g] for g in np.unique(group[known]) if g >= 0}
    out_d, out_u = np.full(n, -1), np.full(n, -1)
    for g, G in members.items():
        others = known[group[known] != g]
        if len(others):
            out_d[G], out_u[G] = nearest(E, of, G, others)
    second = None if second is None else np.asarray(second)
    rows, tested, again = [], 0, 0
    for side, height in sides(linkage, n, level):
        X = np.array(sorted(u for u in side if of[u] >= 0), int)
        if not len(X):
            continue
        G = members[group[X[0]]]
        if 2 * len(X) > len(G) or out_u[X[0]] < 0:
            continue
        rest = np.setdiff1d(G, X)
        tested += 1
        share = '' if second is None else repeats(X, rest, second)
        again += share != '' and share >= REPEATS
        d, u = nearest(E, of, X, rest)
        gap = d - out_d[X]
        if np.median(gap) >= nearer:
            k = int(np.argmax(gap))
            rows.append({'level': level, 'nearer': float(np.median(gap)), 'inside': float(np.median(d)),
                         'outside': float(np.median(out_d[X])), 'side': side, 'group_units': int((group == group[X[0]]).sum()),
                         'unit': int(X[k]), 'in_unit': int(u[k]), 'out_unit': int(out_u[X[k]]),
                         'height': float(height), 'repeats': share})
    return rows, tested, again


def second_groups(second_dir, units, levels):
    """{level: group per unit} of a second plan, which must have the same units and levels."""
    u, layer = (json.load(open(Path(second_dir) / f)) for f in ('units.json', 'layer.json'))
    if any(x['unit_of_tip'] != units['unit_of_tip'] for x in (u, layer)) or u['tips'] != units['tips']:
        raise SystemExit(f'{second_dir}: not a second plan over the same units')
    groups = {x['level']: x['unit_group'] for x in layer['levels']}
    if set(levels) - set(groups):
        raise SystemExit(f'{second_dir}: no level {sorted(set(levels) - set(groups))}')
    return groups


def run(out, corpus_dir, intake_dir=None, procs=8, log=print, second_dir=None):
    """Check every level of CORPUS_DIR/layer.json; write OUT/s58.tsv (a side once, at the coarsest level that
    reports it) and OUT/summary.json. second_dir: a second plan, to say which joins repeat. Returns the rows."""
    corpus_dir, out = Path(corpus_dir), Path(out)
    units, layer = (json.load(open(corpus_dir / f)) for f in ('units.json', 'layer.json'))
    if units['unit_of_tip'] != layer['unit_of_tip']:
        raise SystemExit(f'{corpus_dir}: layer.json was not built from this units.json')
    second = second_groups(second_dir, units, [x['level'] for x in layer['levels']]) if second_dir else {}
    intake_dir = intake_dir or json.load(open(corpus_dir / 'manifest.json')).get('corpus', {}).get('intake')
    if not intake_dir:
        raise SystemExit('the plan does not record its intake: pass --intake')
    found = unit_s58(units, intake_dir)
    types = sorted({x[0] for x in found if x})
    index = {s: k for k, s in enumerate(types)}
    of = np.array([index[x[0]] if x else -1 for x in found])
    log(f'{len(of)} units, {(of >= 0).sum()} with a 5.8S, {len(types)} types')
    E = distances(types, procs)
    size = np.bincount(units['unit_of_tip'], minlength=len(of))
    component = {}
    for t, u, c in zip(units['tips'], units['unit_of_tip'], units['component_of_tip']):
        component.setdefault(u, c)
    rows, seen, counts = [], set(), {}
    for lv in sorted(layer['levels'], key=lambda x: -x['level']):
        got, tested, again = check(E, of, layer['linkage'], lv['unit_group'], lv['level'], second=second.get(lv['level']))
        counts[str(lv['level'])] = {'sides': tested, 'reported': len(got)}
        log(f"level {lv['level']}: {tested} sides of joins, {len(got)} with a nearer 5.8S outside their group")
        if second:
            mine = sum(r['repeats'] >= REPEATS for r in got)
            counts[str(lv['level'])] |= {'reported_repeat': mine, 'others_repeat': again - mine}
            log(f"  the second plan repeats {mine} of those {len(got)} joins, and {again - mine} of the other {tested - len(got)}")
        for r in got:
            key = tuple(sorted(r.pop('side')))
            if key in seen:
                continue
            seen.add(key)
            u, i, o = (r.pop(k) for k in ('unit', 'in_unit', 'out_unit'))
            r['height'], r['repeats'] = round(r['height'], 4), r['repeats'] if r['repeats'] == '' else round(r['repeats'], 3)
            rows.append({**r, 'units': len(key), 'tips': int(size[list(key)].sum()), 'component': component[u], 'tip': found[u][1],
                         'nearest_inside': found[i][1], 'nearest_outside': found[o][1]})
    rows.sort(key=lambda r: (-r['level'], -r['nearer'], -r['tips'], r['tip']))
    out.mkdir(parents=True, exist_ok=True)
    with open(out / 's58.tsv.tmp', 'w', newline='') as f:
        w = csv.DictWriter(f, COLUMNS, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows({**r, **{k: f'{r[k]:g}' for k in ('nearer', 'inside', 'outside')}} for r in rows)
    (out / 's58.tsv.tmp').replace(out / 's58.tsv')
    json.dump({'method': METHOD, 'settings': {'nearer': NEARER, 'far': FAR, 'repeats': REPEATS}, 'units': len(of), 'units_without_58s': int((of < 0).sum()),
               'types': len(types), 'levels': counts, 'rows': len(rows)}, open(out / 'summary.json', 'w'), indent=1)
    log(f"{len(rows)} rows -> {out / 's58.tsv'}")
    return rows
