"""Input writing and write/run modes for ORCA and Q-Chem.

The real programs are not available here, so mode='run' is exercised with a
stand-in executable. Its output only mimics the lines the parsers look for,
so this checks the plumbing, not the parsers against real outputs.
"""
import stat
from pathlib import Path

import numpy as np
import pytest

from pyDC import Structure
from pyDC.Cluster.OrcaTranspiler import OrcaTranspiler
from pyDC.Cluster.QChemTranspiler import QChemTranspiler

STRUC = Path(__file__).resolve().parent.parent / 'Examples' / 'structures'
HE = Structure(['He'], [[0, 0, 0]], name='He')


def fake_program(path, body):
    path.write_text('#!/bin/bash\n' + body, newline='\n')
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return str(path)


# ---- ORCA --------------------------------------------------------------------------
def test_orca_inputs_follow_lab_recipe(tmp_path):
    script = OrcaTranspiler(HE, 'cc-pVTZ', xc=['PBE', 'r2SCAN'], workdir=tmp_path).execute()
    atoms = '\n'.join(HE.atom_lines())
    assert (tmp_path / 'hf.inp').read_text() == f'! RHF cc-pVTZ\n* xyz 0 1\n{atoms}\n*\n'
    pbe = (tmp_path / 'pbe.inp').read_text()
    assert pbe.startswith('! PBE MORead cc-pVTZ\n%moinp "hf.gbw"\n%scf MaxIter 1 end\n* xyz 0 1\n')
    assert (tmp_path / 'r2scan.inp').exists()
    text = script.read_text()
    assert text.index('hf.inp') < text.index('pbe.inp') < text.index('r2scan.inp')


def test_orca_open_shell_and_parallel(tmp_path):
    o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
    OrcaTranspiler(o2, 'def2-SVP', reference='RO', workdir=tmp_path, nprocs=8, maxcore=2000,
                   keywords='TightSCF').execute()
    hf = (tmp_path / 'hf.inp').read_text()
    assert hf.startswith('! ROHF def2-SVP TightSCF\n%pal nprocs 8 end\n%maxcore 2000\n* xyz 0 3\n')
    with pytest.raises(ValueError):
        OrcaTranspiler(o2, 'def2-SVP', reference='CU', workdir=tmp_path)


def test_orca_run_mode(tmp_path):
    orca = fake_program(tmp_path / 'orca', (
        'case "$1" in\n'
        '  hf.inp) echo "SCF CONVERGED AFTER 7 CYCLES"; echo "FINAL SINGLE POINT ENERGY      -2.861153" ;;\n'
        '  pbe.inp) echo "FINAL SINGLE POINT ENERGY      -2.892000" ;;\n'
        'esac\n'))
    res = OrcaTranspiler(HE, 'cc-pVTZ', xc='PBE', workdir=tmp_path / 'job', mode='run', command=orca).execute()
    assert res.e_hf == -2.861153 and res.e_dft == {'PBE': -2.892} and res.converged


# ---- Q-Chem ------------------------------------------------------------------------
def test_qchem_input_follows_lab_example(tmp_path):
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    script = QChemTranspiler(water, 'def2-qzvppd', xc=['pbe', 'r2scan'], workdir=tmp_path, nprocs=4).execute()
    inp = (tmp_path / 'qchem.inp').read_text()
    jobs = inp.split('@@@')
    assert len(jobs) == 2
    for job, xc in zip(jobs, ['pbe', 'r2scan']):
        assert '$molecule\n   0  1\n' in job
        for line in ('jobtype', 'sp'), ('method', xc), ('dc_dft', 'true'), ('basis', 'def2-qzvppd'):
            assert any(l.split() == list(line) for l in job.splitlines())
        assert 'unrestricted' not in job
    assert 'qchem -nt 4 qchem.inp qchem.out' in script.read_text()


def test_qchem_unrestricted_and_extra_rem(tmp_path):
    o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
    QChemTranspiler(o2, 'def2-svp', workdir=tmp_path, rem={'xc_grid': 3}).execute()
    inp = (tmp_path / 'qchem.inp').read_text()
    assert '0  3' in inp and 'unrestricted' in inp and 'xc_grid' in inp
    with pytest.raises(ValueError):
        QChemTranspiler(o2, 'def2-svp', reference='RO', workdir=tmp_path)


def test_qchem_run_mode(tmp_path):
    qchem = fake_program(tmp_path / 'qchem', (
        'cat > "$4" <<EOF\n'
        'Running Job 1 of 2 qchem.inp\n Total energy in the final basis set =      -76.30000000\n'
        'Running Job 2 of 2 qchem.inp\n Total energy in the final basis set =      -76.35000000\n'
        'Thank you very much for using Q-Chem.\nEOF\n'))
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    res = QChemTranspiler(water, 'def2-svp', xc=['pbe', 'r2scan'], workdir=tmp_path / 'job', mode='run',
                          command=qchem).execute()
    assert res.e_dft == {'pbe': -76.3, 'r2scan': -76.35} and res.converged


def qchem_gradient_block(grad):
    """Format an (natm, 3) gradient the way Q-Chem prints it: xyz rows, atoms in columns of 6."""
    lines = [' ' + '-' * 65, ' Gradient of SCF Energy']
    for start in range(0, len(grad), 6):
        idx = range(start, min(start + 6, len(grad)))
        lines.append('     ' + ''.join(f'{i + 1:12d}' for i in idx))
        for k in range(3):
            lines.append(f'{k + 1:5d}  ' + ''.join(f'{grad[i, k]:12.7f}' for i in idx))
    lines += [' Max gradient component =       1.234E-02', ' ' + '-' * 65]
    return '\n'.join(lines)


def test_qchem_gradient_parser_handles_column_blocks():
    from pyDC.Cluster.QChemTranspiler import parse_gradient
    rng = np.random.default_rng(1)
    grad = np.round(rng.normal(scale=0.01, size=(16, 3)), 7)
    text = 'Total energy in the final basis set = -383.0\n' + qchem_gradient_block(grad * 0) + '\n' + \
        qchem_gradient_block(grad) + '\n Total job time: 1s\n'
    assert np.allclose(parse_gradient(text, 16), grad)     # the last block wins
    assert parse_gradient('no gradient here', 16) is None


def test_qchem_force_input_and_run(tmp_path):
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    grads = {'pbe': np.array([[0, 0, 0.012], [0, 0.008, -0.006], [0, -0.008, -0.006]]),
             'r2scan': np.array([[0, 0, 0.010], [0, 0.007, -0.005], [0, -0.007, -0.005]])}
    out = tmp_path / 'fake.out'
    out.write_text('\n'.join(
        f'Running Job {i + 1} of 2 qchem.inp\n Total energy in the final basis set = {-76.3 - i:.8f}\n'
        + qchem_gradient_block(g) for i, g in enumerate(grads.values()))
        + '\nThank you very much for using Q-Chem.\n')
    qchem = fake_program(tmp_path / 'qchem', f'cp {out} "$4"\n')
    res = QChemTranspiler(water, 'def2-svp', xc=list(grads), jobtype='force', workdir=tmp_path / 'job',
                          mode='run', command=qchem).execute()
    for job in (tmp_path / 'job' / 'qchem.inp').read_text().split('@@@'):
        assert any(l.split() == ['jobtype', 'force'] for l in job.splitlines())
    for xc, g in grads.items():
        assert np.allclose(res.gradient[xc], g) and np.allclose(res.forces[xc], -g)
    with pytest.raises(ValueError):
        QChemTranspiler(water, 'def2-svp', jobtype='freq', workdir=tmp_path)


def test_bad_mode_rejected(tmp_path):
    with pytest.raises(ValueError):
        OrcaTranspiler(HE, 'cc-pVTZ', workdir=tmp_path, mode='submit')
