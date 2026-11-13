"""Constrained-UHF (CUHF) for open-shell systems without spin contamination.

Reference:
    T. Tsuchimochi and G. E. Scuseria,
    "Constrained active space unrestricted Hartree-Fock",
    J. Chem. Phys. 134, 064101 (2011).
    https://doi.org/10.1063/1.3549141
"""
from __future__ import annotations

import numpy as np

try:
    from pyscf import scf
except ImportError:
    scf = None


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


if scf is not None:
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
else:
    class CUHF:
        def __init__(self, *args, **kwargs):
            raise ImportError("PySCF is required for CUHF.")


__all__ = ['CUHF', 'get_cuhf_fock']
