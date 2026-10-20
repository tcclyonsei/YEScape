"""HF-DFT with PySCF.

1. Closed shell : RHF density -> PBE, r2SCAN, B3LYP, with density sensitivity
2. Open shell   : U / RO / CU references for O2
3. Dual basis   : HF in def2-SVPD, density projected to def2-QZVPPD

Density sensitivity S = |E_DFA[rho_DFA] - E_DFA[rho_HF]| (Hartree).
"""
from pathlib import Path

from pyDC import Structure
from pyDC.Cluster.PySCFTranspiler import PySCFTranspiler

STRUC = Path(__file__).resolve().parent.parent / 'structures'

# 1. Closed shell
water = Structure.from_xyz(STRUC / 'H2O.xyz')
res = PySCFTranspiler(water, basis='def2-svpd').run(['pbe', 'r2scan', 'b3lyp'], sensitivity=True)
print(res)
print('S (kcal/mol):', {xc: round(s * 627.509474, 3) for xc, s in res.sensitivity.items()})

# 2. Open shell. CUHF here uses the open shells as the active space,
#    so its energy and density match ROHF; UHF differs through spin contamination.
o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
for ref in ('U', 'RO', 'CU'):
    print(PySCFTranspiler(o2, basis='6-31g', reference=ref).run(['pbe', 'r2scan']))

# 3. Dual basis (HF-r2SCAN/def2-SVPD/def2-QZVPPD)
print(PySCFTranspiler(water, basis='def2-svpd', basis2='def2-qzvppd').run('r2scan'))
