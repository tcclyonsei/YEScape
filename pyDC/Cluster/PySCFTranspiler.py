"""HF-DFT (DC-DFT) with PySCF.

Pipeline: HF (R/U/RO/CU) in the primary basis -> optional dual-basis step
-> each functional evaluated once on the HF density (non-self-consistent).
"""
from __future__ import annotations

import warnings

import numpy as np
import scipy.linalg
from pyscf import dft, gto, scf

from ..base import HFDFTResult
from ..struc2input import Structure

REFERENCES = ('R', 'U', 'RO', 'CU')


# --------------------------------------------------------------------------- #
# CUHF
# --------------------------------------------------------------------------- #
def get_cuhf_fock(focka_fockb, dma_dmb, s):
    """Constrained-UHF Fock matrices (Tsuchimochi & Scuseria, JCP 134, 064101 (2011)).

    The core-virtual block of (F_a - F_b)/2 is removed from both spin Fock
    matrices. Core = beta-occupied, virtual = alpha-unoccupied, so the active
    space is exactly the open shells and the converged density equals ROHF's.
    """
    focka, fockb = focka_fockb
    dma, dmb = dma_dmb
    dl = (focka - fockb) * .5
    pc = dmb @ s                          # core projector
    pv = np.eye(s.shape[0]) - dma @ s     # virtual projector
    ld = -(pc.conj().T @ dl @ pv + pv.conj().T @ dl @ pc)
    return np.asarray((focka + ld, fockb - ld))


class CUHF(scf.uhf.UHF):
    """UHF with the CUHF constraint applied to the Fock matrix.

    Built on UHF so it can be used anywhere a UHF object is accepted
    (HF-DFT, post-HF). Energy, mo_coeff, and make_rdm1 follow UHF.
    """

    def get_fock(self, h1e=None, s1e=None, vhf=None, dm=None, cycle=-1, diis=None, *args, **kwargs):
        if h1e is None:
            h1e = self.get_hcore()
        if s1e is None:
            s1e = self.get_ovlp()
        if dm is None:
            dm = self.make_rdm1()
        if vhf is None:
            vhf = self.get_veff(self.mol, dm)
        f = get_cuhf_fock(h1e + vhf, dm, s1e)
        # Hand the constrained Fock to UHF so damping/DIIS/level shift still apply.
        return scf.uhf.get_fock(self, f - vhf, s1e, vhf, dm, cycle, diis, *args, **kwargs)


# --------------------------------------------------------------------------- #
# Dual-basis HF
# --------------------------------------------------------------------------- #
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


# --------------------------------------------------------------------------- #
# Transpiler
# --------------------------------------------------------------------------- #
class PySCFTranspiler:
    """HF-DFT for a cluster with PySCF.

    reference : 'R', 'U', 'RO', 'CU', or 'auto' (R for closed shell, U otherwise)
    basis2    : secondary basis for dual-basis HF-DFT (None = single basis)
    """

    def __init__(self, structure: Structure, basis, reference='auto', basis2=None, *,
                 grids_level=None, conv_tol=1e-9, max_cycle=300, verbose=0, output=None):
        if structure.periodic:
            raise ValueError('PySCFTranspiler handles clusters only; use a PBC transpiler for solids')
        if reference == 'auto':
            reference = 'R' if structure.spin == 0 else 'U'
        reference = reference.upper()
        if reference not in REFERENCES:
            raise ValueError(f'reference must be one of {REFERENCES} or "auto", got {reference!r}')
        if reference == 'R' and structure.spin != 0:
            raise ValueError('RHF needs spin=0; use U, RO, or CU for open shells')

        self.structure = structure
        self.basis = basis
        self.basis2 = basis2
        self.reference = reference
        self.grids_level = grids_level
        self.conv_tol = conv_tol
        self.max_cycle = max_cycle
        self.verbose = verbose
        self.output = output
        self.mf = None

    def build_mol(self, basis, verbose=None, output=None):
        st = self.structure
        return gto.M(atom='\n'.join(st.atom_lines()), basis=basis, charge=st.charge, spin=st.spin,
                     unit='Angstrom', verbose=self.verbose if verbose is None else verbose, output=output)

    def run_hf(self):
        mol = self.build_mol(self.basis, output=self.output)
        mf = {'R': scf.RHF, 'U': scf.UHF, 'RO': scf.ROHF, 'CU': CUHF}[self.reference](mol)
        mf.conv_tol = self.conv_tol
        mf.max_cycle = self.max_cycle
        mf.kernel()
        if not mf.converged:
            warnings.warn(f'{self.reference}HF did not converge in {self.max_cycle} cycles')
        self.mf = mf
        return mf

    def hf_density(self):
        """Return (mol, dm): the HF density in the basis used for the DFT step."""
        if self.mf is None:
            self.run_hf()
        dm = np.asarray(self.mf.make_rdm1())    # drop tags so every reference is treated alike
        if self.basis2 is None:
            return self.mf.mol, dm
        mol2 = self.build_mol(self.basis2, verbose=0)
        return mol2, dual_basis_dm(self.mf.mol, mol2, dm)

    def _ks(self, mol, cls):
        ks = cls(mol)
        if self.grids_level is not None:
            ks.grids.level = self.grids_level
        ks.conv_tol = self.conv_tol
        ks.max_cycle = self.max_cycle
        return ks

    def scf_dft(self, xc, mol=None, dm0=None):
        """Self-consistent DFT energy E_xc[rho_xc] with the same spin treatment as the HF reference.

        R -> RKS, RO -> ROKS, U/CU -> UKS. For dual basis this runs in the secondary basis.
        """
        if mol is None:
            mol, dm0 = self.hf_density()
        cls = {'R': dft.RKS, 'RO': dft.ROKS}.get(self.reference, dft.UKS)
        ks = self._ks(mol, cls)
        ks.xc = xc
        ks.kernel(dm0=dm0)
        if not ks.converged:
            warnings.warn(f'SCF {xc} did not converge in {self.max_cycle} cycles')
        return float(ks.e_tot)

    def run(self, xc='pbe', sensitivity=False):
        """Evaluate functionals on the HF density.

        sensitivity=True also runs self-consistent DFT for each xc, giving
        result.sensitivity = |E[rho_DFA] - E[rho_HF]|.
        """
        xcs = [xc] if isinstance(xc, str) else list(xc)
        mol, dm = self.hf_density()
        ks = self._ks(mol, dft.RKS if dm.ndim == 2 else dft.UKS)

        e_dft = {}
        for f in xcs:
            ks.xc = f
            e_dft[f] = float(ks.energy_tot(dm=dm))
        # The HF density is the SCF starting guess
        e_scf = {f: self.scf_dft(f, mol, dm) for f in xcs} if sensitivity else {}

        s2 = None if self.reference == 'R' else float(self.mf.spin_square()[0])
        basis = self.basis if self.basis2 is None else f'{self.basis}/{self.basis2}'
        return HFDFTResult(self.reference, basis, float(self.mf.e_tot), e_dft, e_scf, s2, bool(self.mf.converged))

    def gradient(self, xc):
        """Reserved for HF-DFT nuclear gradients and higher derivatives (needs a CPHF/Z-vector response)."""
        raise NotImplementedError('HF-DFT gradients are not implemented yet')
