"""VASP HF-DFT: INCAR, KPOINTS, POSCAR, run.sh, and the output parser."""
from pathlib import Path

import numpy as np
import pytest

from pyDC import Structure
from pyDC.PBC.VASPTranspiler import HARTREE_EV, VASPTranspiler

DIAMOND = Structure(
    ['C', 'C'],
    [[0, 0, 0], [0.89175, 0.89175, 0.89175]],
    lattice=[[0, 1.7835, 1.7835], [1.7835, 0, 1.7835], [1.7835, 1.7835, 0]],
    name='diamond',
)

# Simulated VASP OUTCAR snippets
CONVERGED_HF_OUTCAR = """\
  aborting loop because EDIFF is reached
  free  energy   TOTEN  =       -14.84803923 eV
  energy  without entropy=      -14.84803923  energy(sigma->0) =      -14.84803923
  --------------------------------------------------------------------------------
  General timing and accounting informations for this job:
"""

EVAL_R2SCAN_OUTCAR = """\
  free  energy   TOTEN  =       -18.91234567 eV
  energy  without entropy=      -18.91234567  energy(sigma->0) =      -18.91234567
  --------------------------------------------------------------------------------
  General timing and accounting informations for this job:
"""

EVAL_PBE_OUTCAR = """\
  free  energy   TOTEN  =       -18.12345678 eV
  energy  without entropy=      -18.12345678  energy(sigma->0) =      -18.12345678
  --------------------------------------------------------------------------------
  General timing and accounting informations for this job:
"""

SCF_PBE_OUTCAR = """\
  aborting loop because EDIFF is reached
  free  energy   TOTEN  =       -18.13000000 eV
  energy  without entropy=      -18.13000000  energy(sigma->0) =      -18.13000000
  --------------------------------------------------------------------------------
  General timing and accounting informations for this job:
"""


def test_vasp_input_generation(tmp_path):
    job = VASPTranspiler(
        DIAMOND,
        xc=['r2scan', 'pbe'],
        k_grid=(8, 8, 8),
        encut=600,
        potcar_dir='/opt/vasp/potpaw_PBE',
        workdir=tmp_path,
    )
    script_path = job.write_input()
    assert script_path.is_file()

    # 1. POSCAR check
    poscar = (tmp_path / 'POSCAR').read_text()
    assert 'diamond' in poscar
    assert 'C' in poscar

    # 2. KPOINTS check
    kpoints = (tmp_path / 'KPOINTS').read_text()
    assert 'Gamma' in kpoints
    assert '8 8 8' in kpoints

    # 3. INCAR.hf check
    incar_hf = (tmp_path / 'INCAR.hf').read_text()
    assert 'LHFCALC = .TRUE.' in incar_hf
    assert 'LFOCKACE = .TRUE.' in incar_hf
    assert 'AEXX = 1.0' in incar_hf
    assert 'ENCUT = 600' in incar_hf
    assert 'LWAVE = .TRUE.' in incar_hf
    assert 'ISPIN = 1' in incar_hf

    # 4. INCAR.hf_r2scan check
    incar_r2scan = (tmp_path / 'INCAR.hf_r2scan').read_text()
    assert 'ISTART = 1' in incar_r2scan
    assert 'ALGO = Eigenval' in incar_r2scan
    assert 'METAGGA = R2SCAN' in incar_r2scan
    assert 'LWAVE = .FALSE.' in incar_r2scan

    # 5. INCAR.hf_pbe check
    incar_pbe = (tmp_path / 'INCAR.hf_pbe').read_text()
    assert 'ISTART = 1' in incar_pbe
    assert 'ALGO = Eigenval' in incar_pbe
    assert 'GGA = PE' in incar_pbe

    # 6. run.sh check
    script = script_path.read_text()
    assert 'POTCAR_DIR=/opt/vasp/potpaw_PBE' in script
    assert 'cat "$POTCAR_DIR/C/POTCAR" > POTCAR' in script
    assert 'mkdir hf && cd hf' in script
    assert 'cp ../hf/WAVECAR .' in script


def test_open_shell_and_custom_incar(tmp_path):
    box = 12.0
    atom = Structure(
        ['C'],
        [[box / 2, box / 2, box / 2]],
        lattice=np.eye(3) * box,
        spin=2,
        name='C_atom',
    )
    job = VASPTranspiler(
        atom,
        xc='pbe',
        k_grid=(1, 1, 1),
        gamma=True,
        potcar_dir='$MY_PP',
        incar_all={'ISIF': 2},
        incar_hf={'PRECFOCK': 'Fast'},
        workdir=tmp_path,
    )
    job.write_input()

    incar_hf = (tmp_path / 'INCAR.hf').read_text()
    assert 'ISPIN = 2' in incar_hf
    assert 'NUPDOWN = 2' in incar_hf
    assert 'ISIF = 2' in incar_hf
    assert 'PRECFOCK = Fast' in incar_hf

    incar_pbe = (tmp_path / 'INCAR.hf_pbe').read_text()
    assert 'ISPIN = 2' in incar_pbe
    assert 'NUPDOWN = 2' in incar_pbe
    assert 'ISIF = 2' in incar_pbe
    assert 'PRECFOCK' not in incar_pbe


def test_input_validation(tmp_path):
    # Non-periodic structure must fail
    mol = Structure(['H', 'H'], [[0, 0, 0], [0, 0, 0.74]])
    with pytest.raises(ValueError, match='requires a periodic structure'):
        VASPTranspiler(mol, 'pbe', workdir=tmp_path)

    # Missing k_grid
    with pytest.raises(ValueError, match='k_grid must be a 3-element'):
        VASPTranspiler(DIAMOND, 'pbe', k_grid=None, workdir=tmp_path)

    # Invalid functional
    with pytest.raises(ValueError, match='Unsupported VASP functional'):
        VASPTranspiler(DIAMOND, 'unknown_xc', k_grid=(1, 1, 1), workdir=tmp_path)

    # Duplicate functionals
    with pytest.raises(ValueError, match='duplicate functionals'):
        VASPTranspiler(DIAMOND, ['pbe', 'PBE'], k_grid=(1, 1, 1), workdir=tmp_path)


def test_parse_output(tmp_path):
    job = VASPTranspiler(
        DIAMOND,
        xc=['r2scan', 'pbe'],
        k_grid=(8, 8, 8),
        workdir=tmp_path,
    )
    job.write_input()

    # Create mock outputs
    (tmp_path / 'hf').mkdir()
    (tmp_path / 'hf' / 'OUTCAR').write_text(CONVERGED_HF_OUTCAR)

    (tmp_path / 'hf_r2scan').mkdir()
    (tmp_path / 'hf_r2scan' / 'OUTCAR').write_text(EVAL_R2SCAN_OUTCAR)

    (tmp_path / 'hf_pbe').mkdir()
    (tmp_path / 'hf_pbe' / 'OUTCAR').write_text(EVAL_PBE_OUTCAR)

    res = job.parse_output()
    assert res.converged is True
    assert res.reference == 'R'
    assert np.isclose(res.e_hf, -14.84803923 / HARTREE_EV)
    assert np.isclose(res.e_dft['r2scan'], -18.91234567 / HARTREE_EV)
    assert np.isclose(res.e_dft['pbe'], -18.12345678 / HARTREE_EV)


def test_parse_sensitivity(tmp_path):
    job = VASPTranspiler(
        DIAMOND,
        xc='pbe',
        k_grid=(4, 4, 4),
        sensitivity=True,
        workdir=tmp_path,
    )
    job.write_input()

    (tmp_path / 'hf').mkdir()
    (tmp_path / 'hf' / 'OUTCAR').write_text(CONVERGED_HF_OUTCAR)

    (tmp_path / 'hf_pbe').mkdir()
    (tmp_path / 'hf_pbe' / 'OUTCAR').write_text(EVAL_PBE_OUTCAR)

    (tmp_path / 'scf_pbe').mkdir()
    (tmp_path / 'scf_pbe' / 'OUTCAR').write_text(SCF_PBE_OUTCAR)

    res = job.parse_output()
    assert 'pbe' in res.e_dft
    assert 'pbe' in res.e_scf
    assert 'pbe' in res.sensitivity
    expected_s = abs(-18.13000000 - (-18.12345678)) / HARTREE_EV
    assert np.isclose(res.sensitivity['pbe'], expected_s)


def test_parse_oszicar_fallback(tmp_path):
    job = VASPTranspiler(
        DIAMOND,
        xc='pbe',
        k_grid=(4, 4, 4),
        workdir=tmp_path,
    )
    job.write_input()

    # OUTCAR missing, but OSZICAR present
    (tmp_path / 'hf').mkdir()
    (tmp_path / 'hf' / 'OSZICAR').write_text(" 1 F= -.14848039E+02 E0= -.14848039E+02  d E =-.148480E+01\n")

    (tmp_path / 'hf_pbe').mkdir()
    (tmp_path / 'hf_pbe' / 'OSZICAR').write_text(" 1 F= -.18123456E+02 E0= -.18123456E+02  d E =-.181234E+01\n")

    res = job.parse_output()
    assert np.isclose(res.e_hf, -14.848039 / HARTREE_EV, atol=1e-5)
    assert np.isclose(res.e_dft['pbe'], -18.123456 / HARTREE_EV, atol=1e-5)

