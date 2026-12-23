"""A small component whose tips have fewer than three relatives each gets no tree: `regions` does not list
it to build, and `cover` / `build` say so instead of leaving a plan with no shards for `hierarchy` to fail on."""
import json

import pytest

from seqhesion import regions
from seqhesion.__main__ import main

SEQ = 'ACGTTGCAAC' * 30


def _small_region(rd, own, context):
    """A small region dir as regions.small_regions writes it; every sequence is every tip's neighbour."""
    rd.mkdir(parents=True)
    fasta = lambda ids: ''.join(f'>{i}\n{SEQ}\n' for i in ids)  # noqa: E731
    (rd / 'comp.fasta').write_text(fasta(own))
    (rd / 'context.fasta').write_text(fasta(context))
    (rd / 'comp_cent_0.85.fasta').write_text(f'>{own[0]};size=2\n{SEQ}\n')
    (rd / 'knn.tsv').write_text(''.join(f'{t}\t{x}\t90.0\n' for t in own for x in own + context if x != t))
    (rd / 'region.json').write_text(json.dumps({'kind': 'small'}))
    return rd


def test_cover_writes_no_plan_without_shards(tmp_path):
    rd = _small_region(tmp_path / 'a', ['a', 'b'], ['x'])                   # three sequences in all
    with pytest.raises(SystemExit, match='too few related sequences'):
        main(['cover', str(rd), '--plan-only'])
    assert not (rd / 'covers').exists()


def test_an_empty_plan_from_before_is_removed(tmp_path):
    rd = _small_region(tmp_path / 'a', ['a', 'b'], ['x'])
    (rd / 'covers').mkdir()
    (rd / 'covers' / 'manifest.json').write_text('{"scaffold": [], "shards": {}}')
    with pytest.raises(SystemExit, match='too few related sequences'):
        main(['build', str(rd), '--out', str(rd / 'hierarchy.json')])
    assert not (rd / 'covers' / 'manifest.json').exists() and not (rd / 'hierarchy.json').exists()


def test_four_sequences_are_enough(tmp_path):
    rd = _small_region(tmp_path / 'a', ['a', 'b'], ['x', 'y'])
    main(['cover', str(rd), '--plan-only'])
    shards = json.load(open(rd / 'covers' / 'manifest.json'))['shards']
    assert shards and all(set(s['members']) == {'a', 'b'} for s in shards.values())


def test_regions_lists_a_treeless_component_apart(tmp_path, monkeypatch):
    intake, out = tmp_path / 'intake', tmp_path / 'regions'
    intake.mkdir()
    (intake / 'full.derep.fasta').write_text('')
    few, enough = _small_region(out / 'a', ['a', 'b'], ['x']), _small_region(out / 'c', ['c', 'd'], ['x', 'y'])
    monkeypatch.setattr(regions, 'centroid_graph', lambda *a: None)
    monkeypatch.setattr(regions, 'copies', lambda d: {})
    monkeypatch.setattr(regions, 'components', lambda *a: [['a', 'b'], ['c', 'd']])
    monkeypatch.setattr(regions, 'small_regions', lambda *a, **k: [few, enough])
    assert regions.regions(intake, out, log=lambda m: None) == ([], [enough])
    lists = {n: (out / f'{n}.txt').read_text().split() for n in ('large', 'small', 'treeless')}
    assert lists == {'large': [], 'small': [str(enough)], 'treeless': [str(few)]}
