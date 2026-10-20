"""FHI-aims HF-DFT: control.in, geometry.in, run.sh, and the output parser.

The fake outputs below are made of lines copied from real FHI-aims 230214 outputs of
Zenodo 10.5281/zenodo.20672303 (dia-C EOS point 1, tight). Set PYDC_ZENODO to the unpacked
raw_data directory of that record to also parse every X23 and ICE7 HF-DFT output (432 energies).
"""
import os
import re
import shutil
import stat
from pathlib import Path

import numpy as np
import pytest

from pyDC import Structure
from pyDC.PBC.FHIAIMSTranspiler import HARTREE_EV, FHIAIMSTranspiler

DIAMOND = Structure(['C', 'C'], [[0, 0, 0], [0.82537, 0.82537, 0.82537]],
                    lattice=[[0, 1.65075, 1.65075], [1.65075, 0, 1.65075], [1.65075, 1.65075, 0]], name='diamond')

# Real lines: a converged HF run with total_energy_method r2SCAN ...
SCF_OUT = '''\
  Self-consistency cycle converged.
  | Total energy uncorrected      :         -0.206097160794025E+04 eV
  | Total energy post-processed   :         -0.207284995010688E+04 eV
  | Total energy of the DFT / Hartree-Fock s.c.f. calculation      :          -2060.971607940 eV
          Have a nice day.
'''
# ... and a run that reads the HF restart with sc_iter_limit 0 (PBE evaluated on it)
RESTART_OUT = '''\
  | Total energy uncorrected      :         -0.206097159377874E+04 eV
  | Total energy post-processed   :         -0.207111600525003E+04 eV
 *** scf_solver: SCF cycle not converged.
'''


def control_lines(path):
    return [l for l in path.read_text().splitlines() if l.strip()]


def test_control_in_follows_zenodo_recipe(tmp_path):
    job = FHIAIMSTranspiler(DIAMOND, ['r2scan', 'PBE', 'M06-L'], '/opt/aims/species_defaults/defaults_2020/tight',
                            k_grid=(8, 8, 8), occupation='gaussian 0.1', workdir=tmp_path)
    script = job.execute().read_text()
    # dia-C hf_r2scan control.in of the Zenodo data, in the same order
    assert control_lines(tmp_path / 'control.hf_r2scan.in') == [
        'charge 0.0', 'spin none', 'override_warning_libxc', 'xc hf',
        'total_energy_method libxc MGGA_X_R2SCAN+MGGA_C_R2SCAN', 'k_grid 8 8 8',
        'sc_iter_limit 300', 'sc_accuracy_rho 1', 'sc_accuracy_etot 1e-06', 'occupation_type gaussian 0.1',
        'override_illconditioning .true.', 'elsi_restart read_and_write 500']
    pbe = control_lines(tmp_path / 'control.hf_pbe.in')
    assert 'total_energy_method pbe' in pbe and 'sc_iter_limit 0' in pbe and 'override_warning_libxc' not in pbe
    assert 'total_energy_method libxc MGGA_X_M06_L+MGGA_C_M06_L' in control_lines(tmp_path / 'control.hf_m06l.in')
    # species blocks are appended on the machine that runs the script
    assert "SPECIES=/opt/aims/species_defaults/defaults_2020/tight" in script
    assert '"$SPECIES/06_C_default"' in script
    # HF first; only the jobs that read the restart may stop at sc_iter_limit 0
    lines = script.splitlines()
    runs = [l for l in lines if l.startswith('aims.x')]
    assert [r.split()[2] for r in runs] == ['../hf_r2scan.out', '../hf_pbe.out', '../hf_m06l.out']
    assert '|| true' not in runs[0] and all('|| true' in r for r in runs[1:])
    assert lines.index(next(l for l in lines if l.startswith('rm -rf aims_run'))) < lines.index(runs[0])


def test_reconverge_and_open_shell_atom(tmp_path):
    atom = Structure(['C'], [[0, 0, 0]], spin=2, name='C')
    FHIAIMSTranspiler(atom, ['r2scan', 'pbe'], species_dir='$HOME/tight', reuse_hf=False,
                      occupation='gaussian 1e-15', workdir=tmp_path).execute()
    pbe = control_lines(tmp_path / 'control.hf_pbe.in')
    assert 'spin collinear' in pbe and 'sc_iter_limit 300' in pbe and not any(l.startswith('k_grid') for l in pbe)
    script = (tmp_path / 'run.sh').read_text()
    assert 'SPECIES=$HOME/tight' in script and '|| true' not in script


def test_input_validation(tmp_path):
    with pytest.raises(ValueError):
        FHIAIMSTranspiler(DIAMOND, 'pbe', workdir=tmp_path)                    # periodic needs k_grid
    with pytest.raises(ValueError):
        FHIAIMSTranspiler(Structure(['C'], [[0, 0, 0]]), 'pbe', k_grid=(2, 2, 2), workdir=tmp_path)
    with pytest.raises(ValueError):
        FHIAIMSTranspiler(DIAMOND, 'pz-lda', k_grid=(2, 2, 2), workdir=tmp_path)
    with pytest.raises(ValueError):
        FHIAIMSTranspiler(DIAMOND, ['pbe', 'PBE'], k_grid=(2, 2, 2), workdir=tmp_path)


def test_geometry_in_round_trip(tmp_path):
    ase_io = pytest.importorskip('ase.io')
    path = tmp_path / 'geometry.in'
    path.write_text(DIAMOND.to_geometry_in())
    atoms = ase_io.read(path, format='aims')
    assert atoms.get_chemical_symbols() == DIAMOND.symbols
    assert np.allclose(atoms.positions, DIAMOND.coords) and np.allclose(atoms.cell.array, DIAMOND.lattice)


def fake_aims(path, outputs):
    """Stand-in for aims.x: picks the output by the total_energy_method line of control.in."""
    cases = ''.join(f'  *"{key}"*) cat <<\'EOF\'\n{text}EOF\n  {code} ;;\n' for key, (text, code) in outputs.items())
    path.write_text('#!/bin/bash\ncase "$(grep total_energy_method control.in)" in\n' + cases + 'esac\n', newline='\n')
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


def make_species(tmp_path):
    species = tmp_path / 'species'
    species.mkdir()
    (species / '06_C_default').write_text('  species C\n')
    return species


@pytest.mark.skipif(shutil.which('bash') is None, reason='needs bash')
def test_run_mode_with_restart(tmp_path):
    aims = fake_aims(tmp_path / 'aims.x', {'R2SCAN': (SCF_OUT, 'exit 0'), 'pbe': (RESTART_OUT, 'exit 1')})
    res = FHIAIMSTranspiler(DIAMOND, ['r2scan', 'pbe'], make_species(tmp_path), k_grid=(8, 8, 8),
                            workdir=tmp_path / 'job', mode='run', command=aims).execute()
    assert res.e_hf * HARTREE_EV == pytest.approx(-2060.971607940, abs=1e-8)
    assert res.e_dft['r2scan'] * HARTREE_EV == pytest.approx(-2072.84995010688, abs=1e-8)
    assert res.e_dft['pbe'] * HARTREE_EV == pytest.approx(-2071.11600525003, abs=1e-8)
    assert res.converged
    # the species file was appended to control.in on the run machine
    assert (tmp_path / 'job' / 'aims_run' / 'control.in').read_text().endswith('  species C\n')


@pytest.mark.skipif(shutil.which('bash') is None, reason='needs bash')
def test_run_stops_without_species_dir(tmp_path):
    aims = fake_aims(tmp_path / 'aims.x', {'pbe': (SCF_OUT, 'exit 0')})
    job = FHIAIMSTranspiler(DIAMOND, 'pbe', tmp_path / 'missing', k_grid=(2, 2, 2), workdir=tmp_path / 'job',
                            mode='run', command=aims)
    with pytest.raises(RuntimeError, match='exited with code 1'):
        job.execute()
    assert not (tmp_path / 'job' / 'hf_pbe.out').exists()


def test_parser_rejects_unfinished_and_flags_unread_restart(tmp_path):
    job = FHIAIMSTranspiler(DIAMOND, ['r2scan', 'pbe'], k_grid=(8, 8, 8), workdir=tmp_path)
    (tmp_path / 'hf_r2scan.out').write_text(SCF_OUT.replace('Have a nice day.', ''))
    (tmp_path / 'hf_pbe.out').write_text(RESTART_OUT)
    with pytest.raises(RuntimeError, match='did not finish'):
        job.parse_output()
    (tmp_path / 'hf_r2scan.out').write_text(SCF_OUT)
    (tmp_path / 'hf_pbe.out').write_text(RESTART_OUT.replace('-0.206097159377874E+04', '-0.206000000000000E+04'))
    with pytest.warns(UserWarning, match='HF restart'):
        job.parse_output()


ZENODO = os.environ.get('PYDC_ZENODO')


@pytest.mark.skipif(not ZENODO, reason='set PYDC_ZENODO to the unpacked Zenodo raw_data directory')
def test_parser_on_zenodo_outputs(tmp_path):
    """Every X23 and ICE7 HF-DFT energy equals the '| GGA' / '| Meta-GGA' line read by the reproduction scripts."""
    num = r'[-+]?\d+(?:\.\d+)?(?:[Ee][-+]?\d+)?'
    root = Path(ZENODO)
    jobs = [(base, 'out', base.name == 'cry') for base in sorted(root.glob('3-x23/*/*'))]
    jobs += [(base, 'output', base.name != 'water') for base in sorted(root.glob('2-ice7/*')) if base.is_dir()]
    n = 0
    for base, fname, periodic in jobs:
        for basis in ('3z', '4z'):
            xcs = [x for x in ('r2scan', 'pbe', 'revpbe', 'm06l') if (base / f'hf_{x}' / basis / fname).exists()]
            if 'r2scan' not in xcs:
                continue
            work = tmp_path / f'{base.parent.name}_{base.name}_{basis}'
            work.mkdir()
            for x in xcs:
                shutil.copy(base / f'hf_{x}' / basis / fname, work / f'hf_{x}.out')
            lattice = np.eye(3) if periodic else None
            st = Structure(['H'], [[0, 0, 0]], lattice=lattice)
            res = FHIAIMSTranspiler(st, xcs, k_grid=(1, 1, 1) if lattice is not None else None,
                                    workdir=work).parse_output()
            for x in xcs:
                prefix = '| Meta-GGA' if x in ('r2scan', 'm06l') else '| GGA'
                lab = [float(re.findall(num, l)[-1]) for l in (work / f'hf_{x}.out').read_text(errors='ignore')
                       .splitlines() if l.strip().startswith(prefix)][-1]
                assert res.e_dft[x] * HARTREE_EV == pytest.approx(lab, abs=1e-6)
                n += 1
    assert n == 432
