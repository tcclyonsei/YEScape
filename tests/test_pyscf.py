from pathlib import Path

import pytest

pytest.importorskip('pyscf')

from pyscf import dft, scf
from Yescape import Structure
from Yescape.PySCF import CUHF, RWY, RZMP

STRUC = Path(__file__).resolve().parent.parent / 'Examples' / 'structures'

# CUHF/6-31G energies with active space = open shells, provided by T. Tsuchimochi (private communication, 2021)
CUHF_REF = [
    ('O2.xyz', 0, 2, -149.527903),
    ('CN.xyz', 0, 1, -92.140503),
    ('CO+.xyz', 1, 1, -112.173673),
]


@pytest.mark.parametrize('xyz, charge, spin, e_ref', CUHF_REF)
def test_cuhf_reference_energy(xyz, charge, spin, e_ref):
    mol = Structure.from_xyz(STRUC / xyz, charge=charge, spin=spin).to_pyscf(basis='6-31g', verbose=0)
    mf = CUHF(mol).run(verbose=0)
    assert mf.converged
    assert mf.e_tot == pytest.approx(e_ref, abs=2e-6)


def test_cuhf_density_matches_rohf():
    mol = Structure.from_xyz(STRUC / 'O2.xyz', spin=2).to_pyscf(basis='6-31g', verbose=0)
    ro = scf.ROHF(mol).run(verbose=0)
    cu = CUHF(mol).run(verbose=0)
    assert cu.e_tot == pytest.approx(ro.e_tot, abs=1e-7)

    dm_ro = ro.make_rdm1()
    dm_cu = cu.make_rdm1()
    for xc in ['pbe', 'r2scan']:
        e_ro = dft.UKS(mol, xc=xc).energy_tot(dm_ro)
        e_cu = dft.UKS(mol, xc=xc).energy_tot(dm_cu)
        assert e_cu == pytest.approx(e_ro, abs=1e-6)

    s2, _ = cu.spin_square()
    assert s2 == pytest.approx(2.0, abs=1e-6)


def test_kspies_rwy_and_rzmp():
    he = Structure(['He'], [[0, 0, 0]], name='He').to_pyscf(basis='cc-pvdz', verbose=0)
    dm_tar = scf.RHF(he).run(verbose=0).make_rdm1()

    mw = RWY(he, dm_tar)
    mw.run()
    assert mw.converged
    assert mw.Ws == pytest.approx(2.855176, abs=1e-4)

    mz = RZMP(he, dm_tar)
    mz.zscf(16)
    assert mz.converged

