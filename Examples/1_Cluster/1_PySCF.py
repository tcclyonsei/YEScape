"""HF-DFT (DC-DFT) using native PySCF and YESCAPE extensions.

In PySCF, evaluating a DFT functional on a non-self-consistent density matrix (e.g. HF density)
is done natively using `mydft.energy_tot(dm)` with zero SCF iterations.

Yescape.PySCF provides the key specialized extensions:
1. CUHF: Constrained-UHF for open-shell systems without spin contamination
2. dual_basis_dm: Dual-basis HF density projection for large molecular systems
3. KSPies: Kohn-Sham inversion toolkit (Wu-Yang RWY/UWY and Zhao-Morrison-Parr RZMP/UZMP)

Sections:
1. Closed shell: RHF density -> PBE, r2SCAN, B3LYP & Density Sensitivity S
2. Open shell  : UHF vs ROHF vs CUHF references for triplet O2
3. Dual basis  : HF in def2-SVPD, density projected to def2-QZVPPD
4. KS Inversion: Wu-Yang (RWY) Kohn-Sham inversion on target HF density via Yescape.PySCF.KSPies
"""
from pathlib import Path
from pyscf import dft, scf

from Yescape import Structure
from Yescape.PySCF import CUHF, RWY, dual_basis_dm

STRUC = Path(__file__).resolve().parent.parent / 'structures'

# =========================================================================
# 1. Closed Shell: H2O with RHF density
# =========================================================================
print("--- 1. Closed Shell: H2O ---")
water = Structure.from_xyz(STRUC / 'H2O.xyz')
mol = water.to_pyscf(basis='def2-svpd', verbose=0)

# Converge Hartree-Fock to get target density matrix (rho_HF)
mf_hf = scf.RHF(mol).run(verbose=0)
dm_hf = mf_hf.make_rdm1()
print(f"HF total energy: {mf_hf.e_tot:.8f} Eh")

# Evaluate functionals on rho_HF with zero further SCF iterations
xcs = ['pbe', 'r2scan', 'b3lyp']
for xc in xcs:
    # Non-SCF evaluation on HF density (HF-DFT)
    mf_dft = dft.RKS(mol, xc=xc)
    e_hfdft = mf_dft.energy_tot(dm_hf)

    # Standard self-consistent DFT (for density sensitivity S)
    mf_scf = dft.RKS(mol, xc=xc).run(verbose=0)
    e_scf = mf_scf.e_tot

    # Density sensitivity S = |E_DFA[rho_DFA] - E_DFA[rho_HF]|
    s_eh = abs(e_scf - e_hfdft)
    s_kcal = s_eh * 627.509474
    print(f"[{xc.upper():6s}] HF-DFT: {e_hfdft:.8f} Eh | SCF-DFT: {e_scf:.8f} Eh | S: {s_kcal:.3f} kcal/mol")

# =========================================================================
# 2. Open Shell: Triplet O2 (UHF vs ROHF vs CUHF)
# =========================================================================
print("\n--- 2. Open Shell: Triplet O2 ---")
o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
mol_o2 = o2.to_pyscf(basis='6-31g', verbose=0)

# (a) Unrestricted HF (UHF - subject to spin contamination)
uhf = scf.UHF(mol_o2).run(verbose=0)
dm_uhf = uhf.make_rdm1()
ss_uhf, s_uhf = uhf.spin_square()

# (b) Restricted Open-shell HF (ROHF)
rohf = scf.ROHF(mol_o2).run(verbose=0)
dm_rohf = rohf.make_rdm1()
ss_rohf, _ = rohf.spin_square()

# (c) Constrained UHF (CUHF - open shells as active space, <S^2> exact, UHF orbitals)
cuhf = CUHF(mol_o2).run(verbose=0)
dm_cuhf = cuhf.make_rdm1()
ss_cuhf, _ = cuhf.spin_square()

print(f"UHF  E_tot: {uhf.e_tot:.8f} Eh, <S^2>: {ss_uhf:.4f} (spin contamination: {ss_uhf - 2.0:+.4f})")
print(f"ROHF E_tot: {rohf.e_tot:.8f} Eh, <S^2>: {ss_rohf:.4f}")
print(f"CUHF E_tot: {cuhf.e_tot:.8f} Eh, <S^2>: {ss_cuhf:.4f}")

# Evaluate r2SCAN on UHF, ROHF, and CUHF densities
uks = dft.UKS(mol_o2, xc='r2scan')
print(f"HF-r2SCAN (on UHF density) : {uks.energy_tot(dm_uhf):.8f} Eh")
print(f"HF-r2SCAN (on ROHF density): {uks.energy_tot(dm_rohf):.8f} Eh")
print(f"HF-r2SCAN (on CUHF density): {uks.energy_tot(dm_cuhf):.8f} Eh (matches ROHF without spin contamination)")

# =========================================================================
# 3. Dual Basis: Large-basis projection (def2-SVPD -> def2-QZVPPD)
# =========================================================================
print("\n--- 3. Dual Basis HF-DFT: H2O (def2-SVPD -> def2-QZVPPD) ---")
mol_small = water.to_pyscf(basis='def2-svpd', verbose=0)
mol_large = water.to_pyscf(basis='def2-qzvppd', verbose=0)

# 1) Converge HF in the smaller, economical basis set
mf_small = scf.RHF(mol_small).run(verbose=0)
dm_small = mf_small.make_rdm1()

# 2) Project small-basis HF density into large-basis using dual_basis_dm
dm_large = dual_basis_dm(mol_small, mol_large, dm_small)

# 3) Evaluate DFT functional on the projected large-basis density
e_dual_r2scan = dft.RKS(mol_large, xc='r2scan').energy_tot(dm_large)
print(f"Dual-basis HF-r2SCAN (def2-SVPD -> def2-QZVPPD): {e_dual_r2scan:.8f} Eh")

# =========================================================================
# 4. Kohn-Sham Inversion (Yescape.PySCF.KSPies): Wu-Yang (RWY) on H2O
# =========================================================================
print("\n--- 4. Kohn-Sham Inversion (KSPies RWY): H2O ---")
mw = RWY(mol, dm_hf)
mw.run()
print(f"Wu-Yang (RWY) converged: {mw.converged} | Objective Ws: {mw.Ws:.8f} Eh")

