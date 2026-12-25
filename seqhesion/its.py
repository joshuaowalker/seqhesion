"""The one place seqhesion runs pyitsx, so that every step cuts sequences in the same way.

Where a region starts and ends depends on pyitsx's version and on its profiles, and a tip's id is
the content of its cut sequence. So one intake holds the cuts of one version with one set of
profiles: an intake says in pyitsx.json what cut it, and a step that would run anything else on it
stops. PROFILES are the ones that ship with pyitsx (0.2.0 on), so ITSx need not be installed.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pyitsx

PYITSX = os.path.join(os.path.dirname(sys.executable), 'pyitsx')
PROFILES = 'bundled'
STAMP = 'pyitsx.json'


def current():
    return {'pyitsx': pyitsx.__version__, 'pyitsx_profiles': PROFILES}


def made_with(intake_dir):
    """What cut this intake, or None if it does not say. Intakes from before pyitsx.json (seqhesion
    0.4 and older) name only the version, in summary.json, and used ITSx's profiles."""
    for name in (STAMP, 'summary.json'):
        path = Path(intake_dir) / name
        if path.exists():
            s = json.load(open(path))
            return {'pyitsx': s.get('pyitsx'), 'pyitsx_profiles': s.get('pyitsx_profiles', 'itsx')}
    return None


def check(intake_dir):
    """Stop unless this intake was cut by the pyitsx and profiles that would run now."""
    was, now = made_with(intake_dir), current()
    if was != now:
        says = 'does not say what cut it' if was is None else 'was cut by pyitsx {pyitsx} with the {pyitsx_profiles} profiles'.format(**was)
        raise SystemExit(f'{intake_dir} {says}; this is pyitsx {now["pyitsx"]} with the {now["pyitsx_profiles"]} profiles. '
                         'Their cuts must not be mixed: start again from a new intake folder.')


def stamp(intake_dir):
    path = Path(intake_dir) / STAMP
    with open(f'{path}.tmp', 'w') as fh:
        json.dump(current(), fh, indent=1)
    os.replace(f'{path}.tmp', path)


def run(step, fasta, out, *options, cpus=6, quiet=False):
    """`pyitsx STEP` on a FASTA; `out` appears only when it is complete."""
    subprocess.run([PYITSX, step, '-i', str(fasta), '-o', f'{out}.tmp', '--profiles', PROFILES, '--cpus', str(cpus), *options], check=True,
                   **({'stdout': subprocess.DEVNULL, 'stderr': subprocess.DEVNULL} if quiet else {}))
    os.replace(f'{out}.tmp', out)
