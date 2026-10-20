from pathlib import Path

import pytest

pytest.importorskip('pyscf')

from pyDC import Structure
from pyDC.Cluster.PySCFTranspiler import PySCFTranspiler

STRUC = Path(__file__).resolve().parent.parent / 'Examples' / 'structures'

# CUHF/6-31G energies with active space = open shells, provided by T. Tsuchimochi (private communication, 2021)
CUHF_REF = [
    ('O2.xyz', 0, 2, -149.527903),
    ('CN.xyz', 0, 1, -92.140503),
    ('CO+.xyz', 1, 1, -112.173673),
]


@pytest.mark.parametrize('xyz, charge, spin, e_ref', CUHF_REF)
def test_cuhf_reference_energy(xyz, charge, spin, e_ref):
    mol = Structure.from_xyz(STRUC / xyz, charge=charge, spin=spin)
    res = PySCFTranspiler(mol, basis='6-31g', reference='CU').run('pbe')
    assert res.converged
    assert res.e_hf == pytest.approx(e_ref, abs=2e-6)


def test_cuhf_density_matches_rohf():
    o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
    ro = PySCFTranspiler(o2, basis='6-31g', reference='RO').run(['pbe', 'r2scan'])
    cu = PySCFTranspiler(o2, basis='6-31g', reference='CU').run(['pbe', 'r2scan'])
    assert cu.e_hf == pytest.approx(ro.e_hf, abs=1e-7)
    for xc in ro.e_dft:
        assert cu.e_dft[xc] == pytest.approx(ro.e_dft[xc], abs=1e-6)
    assert cu.s2 == pytest.approx(2.0, abs=1e-6)


def test_hf_functional_on_hf_density_returns_hf_energy():
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    res = PySCFTranspiler(water, basis='def2-svp').run('hf')
    assert res.e_dft['hf'] == pytest.approx(res.e_hf, abs=1e-8)


@pytest.mark.parametrize('xyz, charge, spin, reference', [
    ('H2O.xyz', 0, 0, 'R'),
    ('O2.xyz', 0, 2, 'U'),
    ('O2.xyz', 0, 2, 'RO'),
])
def test_sensitivity(xyz, charge, spin, reference):
    mol = Structure.from_xyz(STRUC / xyz, charge=charge, spin=spin)
    res = PySCFTranspiler(mol, basis='6-31g', reference=reference).run(['hf', 'pbe'], sensitivity=True)
    # S = |E[rho_DFA] - E[rho_HF]|; for DFA = HF both densities are the same
    assert res.sensitivity['hf'] == pytest.approx(0, abs=1e-7)
    # E_DFA is minimized by its own SCF density
    assert res.e_scf['pbe'] < res.e_dft['pbe']
    assert res.sensitivity['pbe'] == pytest.approx(res.e_dft['pbe'] - res.e_scf['pbe'])


def test_sensitivity_off_by_default():
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    res = PySCFTranspiler(water, basis='6-31g').run('pbe')
    assert res.e_scf == {} and res.sensitivity == {}
