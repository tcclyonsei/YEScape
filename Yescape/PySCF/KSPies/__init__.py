"""Yescape.PySCF.KSPies: Kohn-Sham Python-based Inversion Evaluation Software.

Integrates the `external/KSPies` submodule (https://github.com/ssnam92/KSPies) directly
under `Yescape.PySCF.KSPies` (and aliased at `Yescape.KSPies`).

Reference:
    S. Nam, R. J. McCarty, H. Park, and E. Sim,
    "KS-pies: Kohn-Sham inversion toolkit",
    J. Chem. Phys. 154, 124122 (2021).
    https://doi.org/10.1063/5.0040941

Submodules & Classes:
    wy   : Wu-Yang Kohn-Sham inversion (`RWY`, `UWY`, `wyscf`, `project_b`, `numint_3c2b`)
    zmp  : Zhao-Morrison-Parr Kohn-Sham inversion (`RZMP`, `UZMP`, `DIIS`)
    util : Density/potential utilities (`mo2ao`, `wfnreader`, `eval_vh`, `eval_vxc`, `parse_guide`)
"""
from __future__ import annotations

from pathlib import Path
import sys
import types
import numpy as np
import scipy.special

# Compatibility shim for SciPy >= 1.15 where sph_harm was replaced by sph_harm_y
if not hasattr(scipy.special, 'sph_harm') and hasattr(scipy.special, 'sph_harm_y'):
    scipy.special.sph_harm = lambda m, n, theta, phi: scipy.special.sph_harm_y(n, m, phi, theta)

# Compatibility fallback if opt_einsum is not installed in the active environment
if 'opt_einsum' not in sys.modules:
    try:
        import opt_einsum  # noqa: F401
    except ImportError:
        _oe = types.ModuleType('opt_einsum')
        _oe.contract = lambda *args, **kwargs: np.einsum(*args, optimize=True)
        sys.modules['opt_einsum'] = _oe

KSPIES_DIR = Path(__file__).resolve().parent.parent.parent.parent / 'external' / 'KSPies'
if KSPIES_DIR.exists() and str(KSPIES_DIR) not in sys.path:
    sys.path.insert(0, str(KSPIES_DIR))

try:
    from kspies import util, wy, zmp
    from kspies.util import eval_vh, eval_vxc, mo2ao, parse_guide, readwfn
    from kspies.wy import RWY, UWY, numint_3c2b, project_b, wyscf
    from kspies.zmp import DIIS, RZMP, UZMP

    # Compatibility shim for PySCF >= 2.12 where get_occ() writes to self.scf_summary['gap']
    for _cls in (RWY, UWY, RZMP, UZMP):
        if _cls is not None and not getattr(_cls, '_yescape_scf_summary_patched', False):
            _orig_init = _cls.__init__

            def _make_patched_init(orig):
                def _patched_init(self, *args, **kwargs):
                    if not hasattr(self, 'scf_summary'):
                        self.scf_summary = {}
                    return orig(self, *args, **kwargs)
                return _patched_init

            _cls.__init__ = _make_patched_init(_orig_init)
            _cls._yescape_scf_summary_patched = True

    wfnreader = readwfn
    HAS_KSPIES = True
except ImportError:
    wy = None
    zmp = None
    util = None
    RWY = None
    UWY = None
    RZMP = None
    UZMP = None
    DIIS = None
    wyscf = None
    project_b = None
    numint_3c2b = None
    mo2ao = None
    readwfn = None
    wfnreader = None
    eval_vh = None
    eval_vxc = None
    parse_guide = None
    HAS_KSPIES = False

__all__ = [
    'wy',
    'zmp',
    'util',
    'RWY',
    'UWY',
    'RZMP',
    'UZMP',
    'DIIS',
    'wyscf',
    'project_b',
    'numint_3c2b',
    'mo2ao',
    'readwfn',
    'wfnreader',
    'eval_vh',
    'eval_vxc',
    'parse_guide',
    'HAS_KSPIES',
    'KSPIES_DIR',
]
