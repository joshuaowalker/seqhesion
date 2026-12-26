"""Chimera checks at intake, independent of pyitsx's own flag.

A chimeric read is near-identical to one clade in that clade's shards and to another clade in the other's,
so one read can chain unrelated clades at fine levels, and because clustering takes the longest sequences
first a joined read also tends to become a centroid and merge whole components (2026-12-17: 89 of 220,211
tips did both). More shards do not repair that (tested), so such reads must not become tips. Two checks
run on the extracted full ITS, before clustering:

  motif        two copies of the conserved 5.8S core: two amplicons joined end to end. One ITS holds one.
  two_parent   one 5.8S, but the ITS1 side and the ITS2 side come from different sequences: each side has
               close relatives among the tips (>= SIDE_ID over >= SIDE_COV of the side), and most of them,
               for either side, do not resemble the other side (< CROSS_ID).

The second is deliberately narrow. Identity here asks whether one read is one molecule; it never groups
tips. Chimeras between relatives pass. A relative that fits both sides may be the same chimera read again,
so it does not clear a tip by itself (until 2026-12-21 it did, and 13 of the 16 chimeras a corpus scan
found in release 20261222.01f had cleared each other); it speaks for the tip, against the relatives
that fit one side only, and a tip passes when those are not the majority on both sides. Nor may a chimera
speak against its own parent: tips are judged twice, the second time without the relatives flagged the first
time (a Samsoniella whose only relatives were its two chimeras). Sides are compared with the relatives' whole
sequences by infix alignment: comparing the relatives with each other instead flagged real length variation
(Leccinum, Armillaria). A relative that is cut short is also compared over the length it has: the bases it
lacks are no sign of another parent (a Lactarius was dropped because its own type sequence ends 80 bases early).

CROSS_ID was 0.80 until 2026-12-25, which let chimeras of clearly different fungi pass (Hypsizygus and
Pleurotus, 0.803). On 218,405 real tips 0.85 with two passes flags 48 more, 44 of them with parents named as
different species or genera, and drops none; above 0.85 Leccinum's length variants start to be flagged.
"""
import subprocess
import tempfile
from pathlib import Path

CORE = 'CGATGAAGAACGCAGCGAAATGCGATA'       # 5.8S, conserved across fungi
CORE_MISMATCHES = 4
CORE_APART = 50                            # two matches closer than this are one copy
SIDE_ID = 0.97
SIDE_COV = 0.9
CROSS_ID = 0.85
SIDE_MIN = (80, 200)                       # bases before the core and from its start, for sides worth searching
RELATIVES = 64                             # close relatives looked up per side: enough to outnumber a repeated chimera
COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')

# a match with <= CORE_MISMATCHES mismatches leaves at least one of CORE_MISMATCHES + 1 pieces intact
_PIECES = [(k * len(CORE) // (CORE_MISMATCHES + 1), (k + 1) * len(CORE) // (CORE_MISMATCHES + 1))
           for k in range(CORE_MISMATCHES + 1)]


def cores(seq):
    """Start positions of the 5.8S core's copies on the strand given (uppercase)."""
    found = set()
    for a, b in _PIECES:
        at = seq.find(CORE[a:b])
        while at >= 0:
            s = at - a
            if s >= 0 and s not in found and s + len(CORE) <= len(seq):
                if sum(x != y for x, y in zip(CORE, seq[s:s + len(CORE)])) <= CORE_MISMATCHES:
                    found.add(s)
            at = seq.find(CORE[a:b], at + 1)
    copies = []
    for s in sorted(found):
        if not copies or s - copies[-1] > CORE_APART:
            copies.append(s)
    return copies


def core_copies(seq):
    """Copies of the core on the strand that holds more of them (for raw input of either strand)."""
    return max(len(cores(seq)), len(cores(seq.translate(COMP)[::-1])))


def sides(seq):
    """(ITS1 side, ITS2 side) cut inside the single 5.8S core, or None if a side is too short to judge."""
    at = cores(seq)
    if len(at) != 1 or at[0] < SIDE_MIN[0] or len(seq) - at[0] < SIDE_MIN[1]:
        return None
    cut = at[0] + len(CORE) // 2
    return seq[:cut], seq[cut:]


def resemblance(side, seq):
    """Identity of `side` to the best-matching stretch of `seq`, over the side's length."""
    import edlib
    return 1 - edlib.align(side, seq, mode='HW', task='distance')['editDistance'] / len(side)


def _likeness(side, k, seq):
    """Resemblance of a read's side k (0: ITS1, 1: ITS2) to a relative's whole sequence `seq`; if the relative's own
    side k is the shorter one, also over its length, and the better of the two counts."""
    r = resemblance(side, seq)
    own = sides(seq) if r < CROSS_ID else None
    return max(r, resemblance(own[k], side)) if own and len(own[k]) < len(side) else r


def verdict(pair, rel1, rel2, seqs):
    """None, or the evidence that the sides come from different sequences. rel1, rel2: each side's close
    relatives, [(identity, tip)], best first. The parents named are each side's closest relatives that do
    not resemble the other side, with the best resemblance any of those reaches."""
    if not rel1 or not rel2:
        return None
    both = {t for _, t in rel1} & {t for _, t in rel2}         # close to both sides: no need to align
    found = []
    for k, rel in ((1, rel1), (0, rel2)):                      # k: the side these relatives were not found by
        fit = sum(t in both for _, t in rel)
        parents = []
        for ident, t in rel:
            if 2 * fit >= len(rel):
                return None
            if t in both:
                continue
            r = _likeness(pair[k], k, seqs[t])
            if r >= CROSS_ID:
                fit += 1
            else:
                parents.append((r, ident, t))
        if 2 * fit >= len(rel):
            return None
        found.append((parents[0][2], parents[0][1], round(max(r for r, _, _ in parents), 3)))
    return dict(zip(('its1_parent', 'its1_identity', 'its1_parent_to_its2_side',
                     'its2_parent', 'its2_identity', 'its2_parent_to_its1_side'), found[0] + found[1]))


def _relatives(queries, db, tmp, threads):
    """{tip: [(identity, tip)]}: up to RELATIVES tips matching each query side, itself excluded, best first."""
    fa, hits = tmp / 'side.fasta', tmp / 'hits.tsv'
    with open(fa, 'w') as f:
        for t, s in queries.items():
            f.write(f'>{t}\n{s}\n')
    subprocess.run(['vsearch', '--usearch_global', str(fa), '--db', str(db), '--self', '--id', str(SIDE_ID), '--query_cov', str(SIDE_COV),
                    '--maxaccepts', str(RELATIVES), '--maxrejects', '32', '--threads', str(threads), '--userout', str(hits),
                    '--userfields', 'query+target+id', '--quiet'], check=True)
    out = {}
    for line in open(hits):
        q, t, ident = line.rstrip('\n').split('\t')
        out.setdefault(q, []).append((float(ident), t))
    return {q: sorted(v, key=lambda x: (-x[0], x[1])) for q, v in out.items()}


def two_parent(tips, threads=6, tmpdir=None):
    """{tip: evidence} for every tip of {tip: extracted sequence} whose two sides have different parents. Two
    passes: relatives flagged in the first are no evidence in the second, which decides."""
    pairs = {t: p for t, p in ((t, sides(s)) for t, s in tips.items()) if p}
    if not pairs:
        return {}
    with tempfile.TemporaryDirectory(dir=tmpdir) as d:
        d = Path(d)
        with open(d / 'tips.fasta', 'w') as f:
            for t, s in tips.items():
                f.write(f'>{t}\n{s}\n')
        rel1, rel2 = (_relatives({t: p[k] for t, p in pairs.items()}, d / 'tips.fasta', d, threads) for k in (0, 1))

    def judged(some, out=()):
        r1, r2 = ({t: [x for x in rel.get(t, ()) if x[1] not in out] for t in some} for rel in (rel1, rel2))
        found = ((t, verdict(pairs[t], r1[t], r2[t], tips)) for t in some)
        return {t: v for t, v in found if v}
    first = judged(pairs)
    return judged(first, first)
