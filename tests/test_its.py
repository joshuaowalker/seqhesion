import json
import random
import shutil

import pytest

from seqhesion import intake, its, place

rng = random.Random(3)
dna = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))
SSU = 'GTCGTAACAAGGTTTCCGTAGGTGAACCTGCGGAAGGATCATTA'                       # rRNA ends, nearly the same in all
S58 = ('AACTTTCAACAACGGATCTCTTGGCTCTCGCATCGATGAAGAACGCAGCGAAATGCGATAAGTAATGTGAATTGCAGAATTCAGTGAATCATCGAATC'  # Agaricomycetes
       'TTTGAACGCATCTTGCGCTCCTTGGTATTCCGAGGAGCATGCCTGTTTGAGTGTCATTA')
LSU = 'ATTTGACCTCAAATCAGGTAGGACTACCCGCTGAACTTAAGCATATC'


def write_input(path, seqs):
    path.write_text(''.join(f'>{intake.content_id(s)}\n{s}\n' for s in seqs))
    return path


@pytest.fixture
def no_itsx(monkeypatch, tmp_path):
    """No ITSx installation to be found: not on PATH, not named."""
    monkeypatch.delenv('PYITSX_HMM_DIR', raising=False)
    tools = tmp_path / 'bin'
    tools.mkdir()
    if shutil.which('vsearch'):
        (tools / 'vsearch').symlink_to(shutil.which('vsearch'))
    monkeypatch.setenv('PATH', f'{tools}:/usr/bin:/bin')


@pytest.mark.skipif(not shutil.which('vsearch'), reason='vsearch is not on PATH')
def test_intake_needs_no_itsx_and_cuts_at_the_junctions(tmp_path, no_itsx):
    spacers = [(dna(180), dna(200)) for _ in range(3)]
    reads = [SSU + a + S58 + b + LSU for a, b in spacers]
    reads[1] = reads[1].translate(intake.COMP)[::-1]
    out = tmp_path / 'intake'
    summary = intake.run(write_input(tmp_path / 'in.fasta', reads), out, cpus=1, log=lambda s: None)
    assert summary['classes']['full'] == 3
    tips = intake.read_fasta(out / 'full.derep.fasta')
    assert {s for _, s in tips} == {a + S58 + b for a, b in spacers}
    assert its.made_with(out) == its.current() == {k: summary[k] for k in ('pyitsx', 'pyitsx_profiles')}
    # placement cuts ITS2 at the same junctions, from whole reads and from tips, which have no LSU left
    whole = place.extract_its2({f'r{i}': r for i, r in enumerate(reads)}, cpus=1)
    cut = place.extract_its2({f'r{i}': a + S58 + b for i, (a, b) in enumerate(spacers)}, cpus=1)
    assert whole == cut == {f'r{i}': b for i, (_, b) in enumerate(spacers)}


def test_every_call_names_the_profiles(tmp_path, monkeypatch):
    calls = []

    def fake(cmd, **kw):
        calls.append(cmd)
        open(cmd[cmd.index('-o') + 1], 'w').close()
    monkeypatch.setattr(its.subprocess, 'run', fake)
    its.run('delimit', 'a', tmp_path / 'x')
    place.extract_its2({'a': 'ACGT'})
    assert [c[c.index('--profiles') + 1] for c in calls] == ['bundled'] * 2 and (tmp_path / 'x').exists()


@pytest.mark.parametrize('name, made', [
    ('summary.json', {'pyitsx': '0.1.1'}),                                       # an intake of seqhesion 0.4 or older
    ('summary.json', {'pyitsx': its.current()['pyitsx']}),                       # ... with today's pyitsx, on ITSx's profiles
    ('pyitsx.json', {**its.current(), 'pyitsx': '0.0.1'}),
    ('pyitsx.json', {**its.current(), 'pyitsx_profiles': 'itsx'}),
    ('delimit.tsv', None),                                                       # does not say
])
def test_an_intake_cut_otherwise_is_refused(tmp_path, monkeypatch, name, made):
    out = tmp_path / 'intake'
    out.mkdir()
    (out / name).write_text(json.dumps(made) if made else 'seq_id\n')
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    monkeypatch.setattr(its.subprocess, 'run', lambda *a, **k: pytest.fail('ran pyitsx'))
    source = write_input(tmp_path / 'in.fasta', [dna(300)])
    with pytest.raises(SystemExit, match='new intake folder'):
        intake.run(source, out)
    with pytest.raises(SystemExit, match='new intake folder'):
        place.cached_its2({'t': 'ACGT'}, out / 'tips.its2.fasta')
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before               # and left as it was


def test_finished_its2_of_an_older_intake_is_still_read(tmp_path):
    (tmp_path / 'summary.json').write_text(json.dumps({'pyitsx': '0.1.1'}))
    (tmp_path / 'tips.its2.fasta').write_text('>t\nACGT\n')
    (tmp_path / 'tips.its2.fasta.ids').write_text('>t\nN\n')
    assert place.cached_its2({'t': 'GGACGTGG'}, tmp_path / 'tips.its2.fasta') == {'t': 'ACGT'}
