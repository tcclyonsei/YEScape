import shutil
from pathlib import Path

import pytest

from Yescape import Structure
from Yescape.Transpile import Disp, DispTranspiler, damping_params

STRUC = Path(__file__).resolve().parent.parent / 'Examples' / 'structures'

# dia-C, EOS point 1 (1-covalent_solids/C/1 in Zenodo 10.5281/zenodo.20672303)
DIAMOND = Structure(['C', 'C'], [[0, 0, 0], [0.82537, 0.82537, 0.82537]],
                    lattice=[[0, 1.65075, 1.65075], [1.65075, 0, 1.65075], [1.65075, 1.65075, 0]], name='diamond')

# d4.out values (Hartree) from the same Zenodo record
ZENODO_D4 = [
    # structure, xc, scheme, energy
    ('x23_01_mol', 'pbe',    'd2c', -2.0464147628038E-02),
    ('x23_01_mol', 'pbe',    'd4',  -1.4468967098515E-02),
    ('x23_01_mol', 'r2scan', 'd2c', -8.1174821704912E-03),
    ('x23_01_mol', 'r2scan', 'd4',  -3.8208296387610E-03),
    ('x23_01_mol', 'revpbe', 'd2c', -5.4843986858618E-02),
    ('x23_01_mol', 'revpbe', 'd4',  -4.7811917351243E-02),
    ('x23_01_mol', 'm06l',   'd2c', -1.2389973247234E-03),
    ('x23_01_mol', 'm06l',   'd4',  -1.4235776250077E-03),
    ('diamond',    'pbe',    'd2c', -2.2447732923395E-02),
    ('diamond',    'pbe',    'd4',  -1.9152452042080E-02),
]


def load(name):
    return DIAMOND if name == 'diamond' else Structure.from_xyz(STRUC / f'{name}.xyz')


def test_param_lookup_normalizes_names():
    assert damping_params('M06-L') == damping_params('m06l')
    assert damping_params('PBE', 'd4')['s8'] == pytest.approx(0.95948085)
    with pytest.raises(KeyError):
        damping_params('pw91')


@pytest.mark.parametrize('name, xc, scheme, e_ref', ZENODO_D4)
def test_energy_matches_zenodo(name, xc, scheme, e_ref):
    pytest.importorskip('dftd4')
    assert DispTranspiler(load(name), xc, scheme).energy() == pytest.approx(e_ref, abs=1e-8)


@pytest.mark.parametrize('name', ['x23_01_mol', 'diamond'])
def test_cli_run_matches_python_api(name, tmp_path):
    pytest.importorskip('dftd4')
    if shutil.which('dftd4') is None:
        pytest.skip('dftd4 program not on PATH')
    d = DispTranspiler(load(name), 'r2scan', 'd2c', workdir=tmp_path, mode='run')
    assert d.execute() == pytest.approx(d.energy(), abs=1e-10)


def test_write_mode_only_writes(tmp_path):
    d = DispTranspiler(load('diamond'), 'pbe', 'd2c', workdir=tmp_path, mode='write', command='/opt/dftd4/bin/dftd4')
    script = d.execute()
    assert script == tmp_path / 'run_d4.sh'
    assert sorted(p.name for p in tmp_path.iterdir()) == ['POSCAR', 'run_d4.sh']
    text = script.read_text()
    assert '/opt/dftd4/bin/dftd4 POSCAR' in text and '--mbdscale 1.0' in text and '\r' not in text
