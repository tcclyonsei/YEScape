"""YESCAPE: Yonsei Electronic Structure Calculations and Property Evaluation.

A modular electronic structure calculation, workflow transpilation, and
property evaluation suite developed at the Theoretical & Computational
Chemistry Laboratory (TCCL), Yonsei University.

Subpackages:
    Yescape.PySCF     : PySCF electronic structure extensions (CUHF, DBHF, KSPies)
    Yescape.Transpile : External code workflow transpilers (Orca, QChem, Disp)
    Yescape.Triage    : Rapid GFN2-xTB reaction triage and TreeSHAP attribution
    Yescape.Dandelion : Automated chemical reaction space sampling (Dand)
"""
from .base import BashTranspiler, HFDFTResult
from .struc2input import Structure
from . import Dandelion
from . import Transpile
from . import Triage
from .Dandelion import load_dandelion_module
from .Transpile import (
    Disp,
    DispTranspiler,
    Dispersion,
    Orca,
    OrcaTranspiler,
    QChem,
    QChemTranspiler,
)
from .Triage import (
    BANDS,
    FLAG,
    LEVERS,
    TriageResult,
    TriageTranspiler,
    classify_coverage,
    launch_webui,
    load_triage_module,
    triage_band,
)

# Aliases
Transpiler = Transpile
Dand = Dandelion
sys_mod = __import__('sys')
sys_mod.modules[f'{__name__}.Dand'] = Dandelion

try:
    from . import PySCF
    from .PySCF import (
        CUHF,
        KSPies,
        RWY,
        RZMP,
        UWY,
        UZMP,
        dual_basis_dm,
        get_cuhf_fock,
    )
    if KSPies is not None:
        sys_mod.modules[f'{__name__}.KSPies'] = KSPies
except ImportError:
    PySCF = None
    CUHF = None
    get_cuhf_fock = None
    dual_basis_dm = None
    KSPies = None
    RWY = None
    UWY = None
    RZMP = None
    UZMP = None

__version__ = '0.2.0'

__all__ = [
    'Structure',
    'HFDFTResult',
    'BashTranspiler',
    'PySCF',
    'CUHF',
    'get_cuhf_fock',
    'dual_basis_dm',
    'KSPies',
    'RWY',
    'UWY',
    'RZMP',
    'UZMP',
    'Transpile',
    'Transpiler',
    'Orca',
    'QChem',
    'Disp',
    'Dispersion',
    'OrcaTranspiler',
    'QChemTranspiler',
    'DispTranspiler',
    'Triage',
    'TriageResult',
    'TriageTranspiler',
    'FLAG',
    'BANDS',
    'LEVERS',
    'triage_band',
    'classify_coverage',
    'load_triage_module',
    'launch_webui',
    'Dandelion',
    'Dand',
    'load_dandelion_module',
]
