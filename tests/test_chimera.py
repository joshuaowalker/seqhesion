import csv
import json
import random
import shutil

import pyitsx
import pytest

from seqhesion import chimera, intake

needs_vsearch = pytest.mark.skipif(not shutil.which('vsearch'), reason='vsearch is not on PATH')
rng = random.Random(1)


def dna(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))


S58 = dna(40) + chimera.CORE + dna(91)                  # one 5.8S for every organism here, as in life


def its(its1=None, its2=None):
    return (its1 or dna(200)) + S58 + (its2 or dna(220))


def mutate(seq, k):
    """k substitutions, none in the core."""
    at = seq.find(chimera.CORE)
    free = [i for i in range(len(seq)) if not at <= i < at + len(chimera.CORE)]
    s = list(seq)
    for i in rng.sample(free, k):
        s[i] = rng.choice([c for c in 'ACGT' if c != s[i]])
    return ''.join(s)


def test_core_copies():
    one = its()
    assert chimera.cores(one) == [240]
    assert chimera.cores(one + its()) == [240, len(one) + 240]
    assert chimera.cores(dna(300)) == []
    assert chimera.core_copies((one + one).translate(chimera.COMP)[::-1]) == 2     # raw input, either strand
    assert chimera.core_copies(one) == 1


def test_core_tolerates_mismatches_up_to_the_limit():
    flank = dna(100)
    for k in (1, chimera.CORE_MISMATCHES, chimera.CORE_MISMATCHES + 1):
        for _ in range(50):                                 # wherever they fall
            c = list(chimera.CORE)
            for i in rng.sample(range(len(c)), k):
                c[i] = {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}[c[i]]
            assert bool(chimera.cores(flank + ''.join(c) + flank)) == (k <= chimera.CORE_MISMATCHES)


def test_core_at_the_sequence_ends():
    assert chimera.cores(chimera.CORE) == [0]
    assert chimera.cores(chimera.CORE[1:] + 'A' * 50) == [] and chimera.cores('A' * 50 + chimera.CORE[:-1]) == []


def test_sides_need_one_core_and_enough_sequence():
    s = its()
    a, b = chimera.sides(s)
    assert a + b == s and len(a) == 240 + len(chimera.CORE) // 2
    assert chimera.sides(s + s) is None and chimera.sides(dna(500)) is None
    assert chimera.sides(s[200:]) is None and chimera.sides(s[:300]) is None


def judge(query, rel1, rel2):
    seqs = {f't{i}': s for i, s in enumerate(rel1 + rel2)}
    ids = list(seqs)
    return chimera.verdict(chimera.sides(query), [(99.0, t) for t in ids[:len(rel1)]], [(99.0, t) for t in ids[len(rel1):]], seqs)


def test_verdict():
    a, b = its(), its()
    joined = chimera.sides(a)[0] + chimera.sides(b)[1]
    why = judge(joined, [a], [b])
    assert why['its1_parent'] == 't0' and why['its2_parent'] == 't1'
    assert max(why['its1_parent_to_its2_side'], why['its2_parent_to_its1_side']) < chimera.CROSS_ID
    assert judge(joined, [a, mutate(joined, 6)], [b]) is None               # as many relatives fit both sides
    assert judge(joined, [a], []) is None and judge(joined, [], [b]) is None     # no evidence on a side
    assert judge(a, [mutate(a, 5)], [mutate(a, 9)]) is None


def test_a_chimera_read_again_does_not_clear_itself():
    a, b = its(), its()
    joined = chimera.sides(a)[0] + chimera.sides(b)[1]
    again = [mutate(joined, 3) for _ in range(2)]
    near = lambda s, n: [mutate(s, 3) for _ in range(n)]
    why = judge(joined, again + near(a, 3), again + near(b, 3))
    assert why['its1_parent'] == 't2' and why['its2_parent'] == 't7'         # the closest parent, not the twin
    assert judge(joined, again + near(a, 2), again + near(b, 3)) is None     # the parents must outnumber the twins ...
    assert judge(joined, again + near(a, 3), again + near(b, 2)) is None     # ... on both sides
    assert judge(a, near(a, 1) + near(joined, 9), near(a, 9)) is None        # a parent is not its chimeras' chimera


def test_verdict_line():
    """Parents may be up to CROSS_ID alike: other genera reach 0.80-0.85 (Hypsizygus and Pleurotus, 0.803)."""
    a = its()
    for alike, chimeric in ((0.82, True), (0.88, False)):
        b = mutate(a, round((1 - alike) * len(a)))
        joined = chimera.sides(a)[0] + chimera.sides(b)[1]
        assert bool(judge(joined, [a], [b])) == chimeric, alike


def test_verdict_passes_length_variants():
    """A long insertion in one relative is not a second parent (Leccinum, Armillaria)."""
    a = its()
    longer = a[:100] + dna(400) + a[100:]
    assert judge(a, [mutate(a, 4)], [longer]) is None
    assert judge(longer, [mutate(longer, 4)], [a]) is None


def test_verdict_passes_a_relative_that_is_cut_short():
    """The missing end of a relative is not a second parent (Lactarius trichodermoides and its type, 2026-12-26)."""
    a, b = its(), its()
    cut = a[:-len(chimera.sides(a)[1]) // 4]
    assert chimera.resemblance(chimera.sides(a)[1], cut) < chimera.CROSS_ID      # by the read's whole side it looks foreign
    far = mutate(chimera.sides(a)[0], 60) + chimera.sides(a)[1]
    assert judge(a, [cut], [far]) is None
    chim = chimera.sides(a)[0] + chimera.sides(b)[1]
    assert judge(chim, [cut], [b])                                               # cut short, and still another sequence


@needs_vsearch
def test_two_parent_finds_only_the_chimera(tmp_path):
    a, b = its(), its()
    tips = {f'a{i}': mutate(a, 3) for i in range(6)} | {f'b{i}': mutate(b, 3) for i in range(6)}
    tips['lone'] = its()
    tips['chim'] = chimera.sides(a)[0] + chimera.sides(b)[1]
    tips['chim_again'] = mutate(tips['chim'], 2)                                 # the two do not clear each other
    found = chimera.two_parent(tips, threads=2, tmpdir=tmp_path)
    assert set(found) == {'chim', 'chim_again'}
    assert found['chim']['its1_parent'][0] == 'a' and found['chim']['its2_parent'][0] == 'b'
    assert list(tmp_path.iterdir()) == []                                        # nothing left behind
    assert chimera.two_parent({'x': dna(400)}, 1) == {}


@needs_vsearch
def test_a_chimera_does_not_speak_against_its_parent(tmp_path):
    """A lone sequence whose only relatives are its own two chimeras (Samsoniella, 2026-12-25)."""
    a, lone = its(), its()
    tips = {f'a{i}': mutate(a, 3) for i in range(6)} | {'lone': lone}
    tips['chim1'] = chimera.sides(a)[0] + chimera.sides(lone)[1]
    tips['chim2'] = chimera.sides(lone)[0] + chimera.sides(a)[1]
    assert 'lone' not in chimera.two_parent(tips, threads=2, tmpdir=tmp_path)
    tips['lone2'] = mutate(lone, 2)                                              # a second read of it settles all three
    assert set(chimera.two_parent(tips, threads=2, tmpdir=tmp_path)) == {'chim1', 'chim2'}


@needs_vsearch
def test_intake_drops_chimeras_and_says_what_found_them(tmp_path):
    """delimit.tsv and full.extract.fasta are written here, as intake reuses them, so pyitsx is not run."""
    a, b = its(), its()
    chim = chimera.sides(a)[0] + chimera.sides(b)[1]
    raw = {**{f'a{i}': mutate(a, 3) for i in range(4)}, **{f'b{i}': mutate(b, 3) for i in range(4)}, 'two_parent': chim,
           'motif': a + b, 'pyitsx': b + a, 'clean_extract': a + b[200:]}    # the last: two cores, one ITS extracted
    ids = {k: intake.content_id(s) for k, s in raw.items()}
    out = tmp_path / 'intake'
    out.mkdir()
    (tmp_path / 'in.fasta').write_text(''.join(f'>{ids[k]}\n{s}\n' for k, s in raw.items()))
    cols = ['seq_id', 'strand', 'chimeric', 'SSU', 'ITS1', '5.8S', 'ITS2', 'LSU']
    with open(out / 'delimit.tsv', 'w') as f:
        f.write('\t'.join(cols) + '\n')
        for k in raw:
            f.write('\t'.join([ids[k], '+', str(k == 'pyitsx'), '-', '1-200', '201-358', '359-578', '-']) + '\n')
    with open(out / 'full.extract.fasta', 'w') as f:
        for k, s in raw.items():
            if k != 'pyitsx':
                f.write(f'>{ids[k]}|full_ITS\n{mutate(a, 4) if k == "clean_extract" else s}\n')
    intake.its.stamp(out)
    log = []
    summary = intake.run(tmp_path / 'in.fasta', out, cpus=2, log=log.append)
    rows = {r['seq_id']: r for r in csv.DictReader(open(out / 'classes.tsv'), delimiter='\t')}
    for k in ('pyitsx', 'motif', 'two_parent'):
        assert (rows[ids[k]]['class'], rows[ids[k]]['chimera_check'], rows[ids[k]]['tip']) == ('chimeric', k, ''), k
    kept = [k for k in raw if k not in ('pyitsx', 'motif', 'two_parent')]
    assert all(rows[ids[k]]['class'] == 'full' and rows[ids[k]]['tip'] and not rows[ids[k]]['chimera_check'] for k in kept)
    assert {k: rows[ids[k]]['s58_cores'] for k in ('a0', 'motif', 'pyitsx', 'two_parent', 'clean_extract')} == {
        'a0': '1', 'motif': '2', 'pyitsx': '2', 'two_parent': '1', 'clean_extract': '2'}
    assert summary['chimeric_by_check'] == {'pyitsx': 1, 'motif': 1, 'two_parent': 1}
    assert summary['two_s58_cores_not_flagged_by_pyitsx'] == 2 and any('WARNING: 2 inputs' in x for x in log)
    assert summary['pyitsx'] == pyitsx.__version__           # the code that runs, not the installed metadata
    assert summary['classes']['chimeric'] == 3 and summary['extracted'] == len(kept)
    listed = {r['seq_id']: r for r in csv.DictReader(open(out / 'chimeras.tsv'), delimiter='\t')}
    assert set(listed) == {ids[k] for k in ('pyitsx', 'motif', 'two_parent')}
    tips = {r['tip'] for r in rows.values() if r['tip']}
    assert listed[ids['two_parent']]['its1_parent'] in tips and not listed[ids['motif']]['its1_parent']
    derep = {l[1:].strip() for l in open(out / 'full.derep.fasta') if l[0] == '>'}
    assert derep == tips and json.load(open(out / 'summary.json')) == summary
