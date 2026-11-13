"""Yescape.PySCF: PySCF electronic structure extensions for YESCAPE.

Submodules:
    cuhf   : Constrained-UHF (CUHF) for open-shell systems without spin contamination
    dbhf   : Dual-basis Hartree-Fock (DBHF) density projection for large molecular systems
    KSPies : Kohn-Sham Python-based Inversion Evaluation Software (Wu-Yang & ZMP inversion)
"""
try:
    from .cuhf import CUHF, get_cuhf_fock
    from .dbhf import dual_basis_dm
    from . import KSPies
    from .KSPies import RWY, RZMP, UWY, UZMP, util, wy, zmp
    HAS_PYSCF = True
except ImportError:
    CUHF = None
    get_cuhf_fock = None
    dual_basis_dm = None
    KSPies = None
    RWY = None
    UWY = None
    RZMP = None
    UZMP = None
    wy = None
    zmp = None
    util = None
    HAS_PYSCF = False

__all__ = [
    'CUHF',
    'get_cuhf_fock',
    'dual_basis_dm',
    'KSPies',
    'RWY',
    'UWY',
    'RZMP',
    'UZMP',
    'wy',
    'zmp',
    'util',
    'HAS_PYSCF',
]
