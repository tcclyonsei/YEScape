"""chemtriage integration.

The real-run tests need a chemtriage checkout and its env; they look for them in
$CHEMTRIAGE_DIR (default ~/triage) and $CHEMTRIAGE_PYTHON (default ~/miniforge3/envs/dsxtb/bin/python)
and compare pyDC's result with a direct predict.py call on the chemtriage examples. (The F2 example
gives S = 4.70 with the current chemtriage checkout, while its expected_output file says 4.87.)
"""
import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

from pyDC import Structure
from pyDC.TriageTranspiler import TriageResult, TriageTranspiler

TRIAGE_DIR = Path(os.environ.get('CHEMTRIAGE_DIR', '~/triage')).expanduser()
TRIAGE_PY = Path(os.environ.get('CHEMTRIAGE_PYTHON', '~/miniforge3/envs/dsxtb/bin/python')).expanduser()
needs_triage = pytest.mark.skipif(not ((TRIAGE_DIR / 'predict.py').exists() and TRIAGE_PY.exists()),
                                  reason='chemtriage checkout or env not found')


def test_write_mode_tokens(tmp_path):
    f2 = Structure(['F', 'F'], [[0, 0, 0], [0, 0, 1.41]], name='F2')
    f = Structure(['F'], [[0, 0, 0]], spin=1, name='F')
    script = TriageTranspiler([(f2, -1), (f, 2)], '/opt/triage', workdir=tmp_path,
                              command='/opt/dsxtb/bin/python').execute()
    assert script.read_text().splitlines()[-1] == \
        '/opt/dsxtb/bin/python /opt/triage/predict.py 1_F2.xyz:0:0:-1 2_F.xyz:0:1:+2 > triage.out'
    assert (tmp_path / '2_F.xyz').read_text().startswith('1\n')


def test_periodic_species_get_lattice_and_z(tmp_path):
    cell = Structure(['C', 'C'], [[0, 0, 0], [0.89, 0.89, 0.89]],
                     lattice=np.eye(3) * 3.57, name='diamond')
    atom = Structure(['C'], [[0, 0, 0]], spin=2, name='C')
    script = TriageTranspiler([(cell, -1, 2), (atom, 2)], '/opt/triage', workdir=tmp_path).execute()
    assert '1_diamond.xyz:0:0:-1:2 2_C.xyz:0:2:+2' in script.read_text()
    assert (tmp_path / '1_diamond.xyz').read_text().splitlines()[1].startswith('Lattice="3.5700000000 0.0')
    with pytest.raises(ValueError):
        TriageTranspiler([(atom, 1, 2)], '/opt/triage')
    with pytest.raises(ValueError):
        TriageTranspiler([(atom, 0.5)], '/opt/triage')


def test_home_in_triage_dir_is_expanded(tmp_path):
    f = Structure(['F'], [[0, 0, 0]], spin=1, name='F')
    script = TriageTranspiler([(f, 1)], '~/triage', workdir=tmp_path).execute()
    assert f'{Path.home()}/triage/predict.py' in script.read_text()


def test_flag():
    assert TriageResult(2.0, 'BE CAUTIOUS').flagged and not TriageResult(1.99, 'LIKELY SAFE').flagged


@needs_triage
@pytest.mark.parametrize('species', [
    [('f2.xyz', 0, 0, -1), ('f.xyz', 0, 1, 2)],                    # F2 -> 2 F, sensitive
    [('water_dimer.xyz', 0, 0, -1), ('water.xyz', 0, 0, 2)],       # water dimer binding, safe
])
def test_matches_direct_predict_run(species, tmp_path):
    """pyDC rewrites the geometries and calls predict.py; the result must equal a direct call."""
    tokens = [f'examples/{xyz}:{q}:{u}:{c}' for xyz, q, u, c in species]
    direct_out = subprocess.run([str(TRIAGE_PY), 'predict.py', *tokens], cwd=TRIAGE_DIR,
                                capture_output=True, text=True, check=True).stdout
    direct = float(re.search(r'S = (\d+\.\d+) kcal/mol', direct_out).group(1))

    reaction = [(Structure.from_xyz(TRIAGE_DIR / 'examples' / xyz, charge=q, spin=u), c) for xyz, q, u, c in species]
    res = TriageTranspiler(reaction, TRIAGE_DIR, workdir=tmp_path, mode='run', command=str(TRIAGE_PY)).execute()
    assert res.S == direct
    assert res.tier in direct_out and res.applicability
