"""Dual-basis Hartree-Fock density projection for large molecular systems.

Reference:
    Y. Kim, S. Cho, S. Song, K. Burke, and E. Sim,
    "Extending Density-Corrected DFT to Large Molecular Systems",
    J. Phys. Chem. Lett. 16, 939–947 (2025).
    https://doi.org/10.1021/acs.jpclett.4c02852
"""
from __future__ import annotations

import numpy as np
import scipy.linalg

try:
    from pyscf import scf
except ImportError:
    scf = None


def _occupied_dm(fock, s, nocc):
    _, c = scipy.linalg.eigh(fock, s)
    return c[:, :nocc] @ c[:, :nocc].conj().T


def dual_basis_dm(mol1, mol2, dm1):
    """Project an HF density from basis mol1 into the larger basis mol2.

    One Fock matrix is built in mol2 from the mol1 density through mixed-basis
    J/K integrals and diagonalized once (Kim et al., SI of "Extending
    Density-Corrected DFT to Large Molecular Systems").
    A 2D dm1 gives a restricted density; a (2, n, n) dm1 (U/RO/CU) gives an
    unrestricted one built from separate alpha/beta Fock matrices.
    """
    if scf is None:
        raise ImportError("PySCF is required for dual_basis_dm.")

    dm1 = np.asarray(dm1)
    intor = 'int2e_cart' if mol2.cart else 'int2e_sph'
    s = mol2.intor_symmetric('int1e_ovlp')
    h = scf.hf.get_hcore(mol2)
    dms = [dm1] if dm1.ndim == 2 else [dm1[0], dm1[1]]

    vj = scf.jk.get_jk((mol2, mol2, mol1, mol1), sum(dms), scripts='ijkl,lk->ij', intor=intor, aosym='s4')
    vk = [scf.jk.get_jk((mol2, mol1, mol1, mol2), d, scripts='ijkl,jk->il', intor=intor) for d in dms]

    if dm1.ndim == 2:
        return 2 * _occupied_dm(h + vj - .5 * vk[0], s, mol2.nelectron // 2)
    na, nb = mol2.nelec
    return np.asarray((_occupied_dm(h + vj - vk[0], s, na),
                       _occupied_dm(h + vj - vk[1], s, nb)))


__all__ = ['dual_basis_dm', '_occupied_dm']
