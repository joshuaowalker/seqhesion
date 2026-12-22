"""Sequences that alone hold two unrelated crowds together: a check on finished fine hierarchies. REPORT ONLY:
nothing here changes a tree, a group or a release.

A chimera that got past the intake (`chimera`) sits beside one parent's relatives in their shards and beside
the other's in theirs. The two parents, not being neighbours, are hardly ever in a tree together, and average
linkage counts observed pairs only, so nothing speaks against the join. That leaves a mark that needs no
knowledge of what a chimera looks like: inside one tree, two tips close to a third are close to each other, so
close neighbours of one tip that nothing else links are either a contradiction between trees or a comparison
nobody made. Two steps, the second to tell which:

  suspects   take a tip out. Its near neighbours (join level <= near), linked wherever two of them join at
             <= linked, fall into separate crowds of MIN_CROWD tips or more. Its look-alikes are taken out with
             it: neighbours linked to all the others, as it is itself. Otherwise the copies of a chimera read more
             than once would each hold the crowds together for the other. But look-alikes as many as the second
             crowd speak for the link, not against it (in a tight group of one species most tips are alike), and
             then the tip is no suspect. Repeated without the suspects found, up to ROUNDS times, at each of SCALES.
  referee    one more tree per crowd after the largest, holding both, some of their surroundings, and no suspect.
             The median join level across the two crowds decides: >= APART, the suspect was a 'bridge'; below, the
             crowds are relatives that had not been compared, 'related'. 'unsettled': without the other suspects
             there are no two crowds left to compare.

Verification shards that keep the suspect in do not help: it pulls the crowds together in the new tree too.

What it cannot see: a chimera with fewer than MIN_CROWD near neighbours on either side. Those hold no groups
together. The settings come from one release with known chimeras (20261201.01f) and are not independently
validated. There 20 of the 23 bridges were known chimeras; the other three, ordinary sequences, came out just over
APART (0.46-0.49), and a chimera of two genera of one family just under it (0.39). A level read from one tree is
rough, so take 0.35-0.55 as open and look at the sequence. Hence a report, not a filter.
"""
import csv
import json
import random
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from . import coassoc, cover, hierarchy, shardtrees
from .fasta import read_fasta

SCALES = ((0.05, 0.2), (0.1, 0.3))         # (near, linked)
MIN_CROWD = 3
ROUNDS = 3
CROWD_TIPS = 30                            # of each crowd in a referee tree, nearest the suspect first
NEARBY = 60                                # other tips in it, joining a crowd's tips at <= the widest `linked`
APART = 0.45
METHOD = 'bridges v1 (2026-12-21)'
COLUMNS = ('tip', 'component', 'verdict', 'level', 'near', 'crowds', 'crowd_1', 'crowd_2', 'closest_1', 'closest_2',
           'pairs', 'compared')


def graph(i, j, level, n, top):
    """Symmetric sparse matrix of the join levels <= top (0 is stored as a tiny number, never dropped)."""
    from scipy.sparse import csr_matrix
    q = level <= top
    i, j, v = i[q], j[q], np.maximum(level[q], 1e-9)
    return csr_matrix((np.r_[v, v], (np.r_[i, j], np.r_[j, i])), shape=(n, n))


def crowds(G, c, near, out):
    """The crowds of MIN_CROWD tips or more that tip c's near neighbours fall into without it and its look-alikes
    (neighbours linked to all the others): arrays of tips, nearest c first, the largest crowd first; [] unless
    there are two, the second larger than the look-alikes are many. G: graph at `linked`; out: mask of tips to
    leave out."""
    from scipy.sparse.csgraph import connected_components
    a, b = G.indptr[c], G.indptr[c + 1]
    nb, d = G.indices[a:b], G.data[a:b]
    q = (d <= near) & ~out[nb]
    nb, d = nb[q], d[q]
    if len(nb) < 2 * MIN_CROWD:
        return []
    S = G[nb][:, nb]
    like = np.diff(S.indptr) == len(nb) - 1
    if like.any():
        if (~like).sum() < 2 * max(MIN_CROWD, like.sum() + 1):
            return []
        nb, d, S = nb[~like], d[~like], S[~like][:, ~like]
    k, label = connected_components(S, directed=False)
    if k < 2:
        return []
    order = np.lexsort((nb, d))
    parts = [nb[order][label[order] == x] for x in range(k)]
    parts = sorted((p for p in parts if len(p) >= MIN_CROWD), key=lambda p: (-len(p), p[0]))
    return parts if len(parts) > 1 and len(parts[1]) > like.sum() else []


def suspects(i, j, level, n, scales=SCALES):
    """{tip: scale} for every tip whose near neighbours fall apart without it. i, j, level: every observed
    pair of a component's n tips with its join level."""
    found = {}
    for near, linked in scales:
        G = graph(i, j, level, n, linked)
        out = np.zeros(n, bool)
        todo = range(n)
        for _ in range(ROUNDS):
            new = [c for c in todo if not out[c] and crowds(G, c, near, out)]
            if not new:
                break
            out[new] = True
            for c in new:
                found.setdefault(int(c), (near, linked))
            todo = np.unique(np.concatenate([G.indices[G.indptr[c]:G.indptr[c + 1]] for c in new]))
    return found


def referees(i, j, level, n, tips, found):
    """One record per suspect, with the members of its referee trees: the largest crowd against each other one."""
    wide = graph(i, j, level, n, max(linked for _, linked in SCALES))
    graphs = {s: graph(i, j, level, n, s[1]) for s in set(found.values())}
    rows = []
    for c, scale in sorted(found.items()):
        out = np.zeros(n, bool)
        out[[t for t in found if t != c]] = True
        parts = crowds(graphs[scale], c, scale[0], out)
        near = graphs[scale].indices[graphs[scale].indptr[c]:graphs[scale].indptr[c + 1]]
        away = set(found) | (set(near.tolist()) - {int(t) for p in parts for t in p})     # its look-alikes, and scraps
        row = {'tip': tips[c], 'near': scale[0], 'crowds': len(parts), 'trees': []}
        rng = random.Random(tips[c])
        for p in parts[1:]:
            A, B = parts[0], p
            inA, inB = np.zeros(n, bool), np.zeros(n, bool)
            inA[A], inB[B] = True, True
            seen = int((inA[i] & inB[j]).sum() + (inB[i] & inA[j]).sum())
            a, b = A[:CROWD_TIPS], B[:CROWD_TIPS]
            around = {int(t) for x in np.r_[a, b] for t in wide.indices[wide.indptr[x]:wide.indptr[x + 1]]}
            around = sorted(around - away - set(a.tolist()) - set(b.tolist()))
            extra = rng.sample(around, min(NEARBY, len(around)))
            row['trees'].append({'a': [tips[t] for t in a], 'b': [tips[t] for t in b], 'extra': [tips[t] for t in extra],
                                 'sizes': [len(A), len(B)], 'pairs': len(A) * len(B), 'compared': seen})
        rows.append(row)
    return rows


def _scan(job):
    """(component, tips, suspect records, the sequences their trees need) for one region."""
    region, covers = Path(job[0]), job[1]
    seqs = read_fasta(region / 'comp.fasta')
    tips = sorted(seqs)
    n = len(tips)
    if n < 2 * MIN_CROWD + 1:
        return region.name, n, [], {}
    _, _, _, lines, widths = hierarchy.pooled_trees(region / covers)
    keys, level, _, _ = coassoc.consensus_levels(lines, widths, {t: k for k, t in enumerate(tips)}, 1)
    i, j = keys // n, keys % n
    rows = referees(i, j, level, n, tips, suspects(i, j, level, n))
    need = {t for r in rows for x in r['trees'] for t in x['a'] + x['b'] + x['extra']}
    return region.name, n, rows, {t: seqs[t] for t in need}


def apart(line, a, b):
    """Median join level between tips a and tips b in one prepared tree."""
    from ete3 import Tree
    tips = a + b
    t = Tree(line, format=5)
    index = {l.name: k for k, l in enumerate(t.iter_leaves())}
    J = coassoc.join_matrix(t, index)[1]
    at = [index[x] for x in tips]
    return float(np.median(J[np.ix_(at[:len(a)], at[len(a):])]))


def run(out, regions, covers='covers', procs=8, log=print):
    """Scan the built REGIONS, settle every suspect, write OUT/bridges.tsv and OUT/summary.json; the referee
    trees stay in OUT/trees (cached, so a second run is quick). Returns the rows, bridges first."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    size = {str(r): (Path(r) / covers / 'coassoc' / 'cover0.nwk').stat().st_size for r in regions}
    jobs = [(r, covers) for r in sorted(size, key=lambda r: (-size[r], r))]
    n_tips, found, seqs = 0, [], {}
    with Pool(procs) as pool:
        for name, n, rows, need in pool.imap_unordered(_scan, jobs):
            n_tips += n
            seqs.update(need)
            found += [{'component': name, **r} for r in rows]
    found.sort(key=lambda r: (r['component'], r['tip']))
    log(f'{len(jobs)} components, {n_tips} tips: {len(found)} suspects')
    shards = {f"{r['tip']}.{k}": x for r in found for k, x in enumerate(r['trees'])}
    lines = {}
    if shards:
        man = {'scaffold': [], 'shards': {s: {'cover': 0, 'seed': x['a'][0], 'members': x['a'] + x['b'] + x['extra'], 'context': []}
                                          for s, x in shards.items()}}
        json.dump(man, open(out / 'manifest.json', 'w'))
        cover.build_trees(man, seqs, out / 'trees', procs, log=log)
        shardtrees.export(out, 0, procs, log=log)
        lines = dict(zip(*shardtrees.read(out, 0)[:2]))
    rows = []
    for r in found:
        judged = [(apart(lines[f"{r['tip']}.{k}"], x['a'], x['b']), x) for k, x in enumerate(r['trees'])]
        row = {'tip': r['tip'], 'component': r['component'], 'verdict': 'unsettled', 'near': r['near'], 'crowds': r['crowds']}
        if judged:
            level, x = max(judged, key=lambda y: y[0])
            row.update(verdict='bridge' if level >= APART else 'related', level=round(level, 3), crowd_1=x['sizes'][0],
                       crowd_2=x['sizes'][1], closest_1=x['a'][0], closest_2=x['b'][0], pairs=x['pairs'], compared=x['compared'])
        rows.append(row)
    kinds = ('bridge', 'unsettled', 'related')
    rows.sort(key=lambda r: (kinds.index(r['verdict']), -r.get('level', 0), r['tip']))
    with open(out / 'bridges.tsv.tmp', 'w', newline='') as f:
        w = csv.DictWriter(f, COLUMNS, delimiter='\t', restval='', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    (out / 'bridges.tsv.tmp').replace(out / 'bridges.tsv')
    count = {k: sum(r['verdict'] == k for r in rows) for k in kinds}
    json.dump({'method': METHOD, 'settings': {'scales': SCALES, 'min_crowd': MIN_CROWD, 'rounds': ROUNDS, 'apart': APART},
               'components': len(jobs), 'tips': n_tips, 'suspects': len(rows), 'verdicts': count},
              open(out / 'summary.json', 'w'), indent=1)
    log(f"{count['bridge']} bridges, {count['related']} related, {count['unsettled']} unsettled -> {out / 'bridges.tsv'}")
    return rows
