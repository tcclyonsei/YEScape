"""Dual-basis HF-DFT checks.

1. Reproduce the SI script of Kim et al., J. Phys. Chem. Lett. 16, 939 (2025), exactly.
2. Rebuild the dual-basis Fock from explicit mixed-basis integrals, independent of scf.jk.get_jk.
3. Structural properties: idempotency, electron count, R/U consistency, same-basis identity, energy ordering.
"""
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip('pyscf')

from pyscf import dft, gto, lib, scf
from scipy.linalg import eigh

from Yescape import Structure
from Yescape.PySCF import CUHF, dual_basis_dm

STRUC = Path(__file__).resolve().parent.parent / 'Examples' / 'structures'


def si_script(coord, b1, b2, xc):
    """The SI example, unchanged apart from removing the output file."""
    mol1 = gto.M(atom=coord, verbose=0, basis=b1)
    myhf = scf.RHF(mol1)
    myhf.max_cycle = 300
    myhf.kernel()
    Dsc = myhf.make_rdm1()
    mol2 = gto.M(atom=coord, verbose=0, basis=b2)
    mf = scf.RHF(mol2)
    Nocc = mol2.nelectron // 2
    S = mf.get_ovlp()
    H = mf.get_hcore()
    J = scf.jk.get_jk((mol2, mol2, mol1, mol1), Dsc, scripts='ijkl,lk->ij', aosym='s4')
    K = scf.jk.get_jk((mol2, mol1, mol1, mol2), Dsc, scripts='ijkl,jk->il')
    F = H + J - .5 * K
    e, C = eigh(F, S)
    Dhfpc = 2 * lib.einsum('ik,jk->ij', C[:, :Nocc], C[:, :Nocc], optimize=True)
    mydft = dft.RKS(mol2)
    mydft.xc = xc
    return mydft.energy_tot(Dhfpc)


def reference_dual_dm(mol1, mol2, dm1):
    """Dual-basis density from explicit (mol2 mol2 | mol1 mol1) and (mol2 mol1 | mol1 mol2) integrals."""
    n2 = mol2.nao
    eri = gto.conc_mol(mol2, mol1).intor('int2e')
    coul = eri[:n2, :n2, n2:, n2:]
    exch = eri[:n2, n2:, n2:, :n2]
    s = mol2.intor('int1e_ovlp')
    h = mol2.intor('int1e_kin') + mol2.intor('int1e_nuc')

    def occ(f, n):
        c = eigh(f, s)[1][:, :n]
        return c @ c.T

    if dm1.ndim == 2:
        f = h + np.einsum('ijkl,lk->ij', coul, dm1) - .5 * np.einsum('ijkl,jk->il', exch, dm1)
        return 2 * occ(f, mol2.nelectron // 2)
    vj = np.einsum('ijkl,lk->ij', coul, dm1[0] + dm1[1])
    na, nb = mol2.nelec
    return np.array([occ(h + vj - np.einsum('ijkl,jk->il', exch, dm1[0]), na),
                     occ(h + vj - np.einsum('ijkl,jk->il', exch, dm1[1]), nb)])


def hf_pair(xyz, b1, b2, charge=0, spin=0, reference='auto'):
    st = Structure.from_xyz(STRUC / xyz, charge=charge, spin=spin)
    mol1 = st.to_pyscf(basis=b1, verbose=0)
    mol2 = st.to_pyscf(basis=b2, verbose=0)
    if spin == 0 and reference in ('auto', 'R'):
        mf = scf.RHF(mol1).run(verbose=0)
    elif reference == 'CU':
        mf = CUHF(mol1).run(verbose=0)
    elif reference == 'RO':
        mf = scf.ROHF(mol1).run(verbose=0)
    else:
        mf = scf.UHF(mol1).run(verbose=0)
    return mol1, mol2, np.asarray(mf.make_rdm1())


def test_matches_si_script():
    coord = 'H 0 0 0; H 0 0 0.9'
    e_si = si_script(coord, 'def2-svpd', 'def2-qzvpd', 'r2scan')
    h2 = Structure(['H', 'H'], [[0, 0, 0], [0, 0, 0.9]])
    mol1 = h2.to_pyscf(basis='def2-svpd', verbose=0)
    mol2 = h2.to_pyscf(basis='def2-qzvpd', verbose=0)
    mf = scf.RHF(mol1).run(verbose=0)
    dm2 = dual_basis_dm(mol1, mol2, mf.make_rdm1())
    e_calc = dft.RKS(mol2, xc='r2scan').energy_tot(dm2)
    assert e_calc == pytest.approx(e_si, abs=1e-8)


def test_restricted_matches_explicit_integrals():
    mol1, mol2, dm1 = hf_pair('H2O.xyz', '6-31g', 'cc-pvdz')
    assert np.allclose(dual_basis_dm(mol1, mol2, dm1), reference_dual_dm(mol1, mol2, dm1), atol=1e-8)


@pytest.mark.parametrize('reference', ['U', 'RO', 'CU'])
def test_open_shell_matches_explicit_integrals(reference):
    mol1, mol2, dm1 = hf_pair('H2O.xyz', '6-31g', 'cc-pvdz', charge=1, spin=1, reference=reference)
    assert np.allclose(dual_basis_dm(mol1, mol2, dm1), reference_dual_dm(mol1, mol2, dm1), atol=1e-8)


@pytest.mark.parametrize('charge, spin', [(0, 0), (1, 1)])
def test_idempotent_with_right_electron_count(charge, spin):
    mol1, mol2, dm1 = hf_pair('H2O.xyz', 'def2-svp', 'def2-tzvp', charge, spin)
    dm2 = dual_basis_dm(mol1, mol2, dm1)
    s = mol2.intor('int1e_ovlp')
    if dm2.ndim == 2:
        assert np.allclose(dm2 @ s @ dm2, 2 * dm2, atol=1e-8)
        assert np.trace(dm2 @ s) == pytest.approx(mol2.nelectron)
    else:
        for d, n in zip(dm2, mol2.nelec):
            assert np.allclose(d @ s @ d, d, atol=1e-8)
            assert np.trace(d @ s) == pytest.approx(n)


def test_unrestricted_branch_reduces_to_restricted_for_closed_shell():
    mol1, mol2, dm1 = hf_pair('H2O.xyz', 'def2-svp', 'def2-tzvp')
    dr = dual_basis_dm(mol1, mol2, dm1)
    du = dual_basis_dm(mol1, mol2, np.array([dm1 / 2, dm1 / 2]))
    assert np.allclose(du[0] + du[1], dr, atol=1e-8)


def test_same_basis_is_identity():
    mol1, _, dm1 = hf_pair('H2O.xyz', 'def2-svp', 'def2-svp')
    assert np.allclose(dual_basis_dm(mol1, mol1, dm1), dm1, atol=1e-6)


def test_hf_energy_lies_between_small_and_large_basis():
    water = Structure.from_xyz(STRUC / 'H2O.xyz')
    mol_s = water.to_pyscf(basis='def2-svpd', verbose=0)
    mol_l = water.to_pyscf(basis='def2-tzvppd', verbose=0)
    mf_s = scf.RHF(mol_s).run(verbose=0)
    mf_l = scf.RHF(mol_l).run(verbose=0)
    dm_dual = dual_basis_dm(mol_s, mol_l, mf_s.make_rdm1())
    e_dual = scf.RHF(mol_l).energy_tot(dm_dual)
    assert mf_l.e_tot <= e_dual < mf_s.e_tot
