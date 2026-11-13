# Periodic DC-DFT with CP2K (Bulk Liquid Water)

This directory provides native, ready-to-run CP2K input files for performing periodic Density-Corrected DFT (DC-DFT) on a periodic bulk water box (64 $\text{H}_2\text{O}$ molecules, 192 atoms, cubic box $L = 12.4172\text{ \AA}$).

---

## Key Features in CP2K

1. **Truncated Coulomb Potential for Periodic Exact Exchange**:
   - In periodic systems, the standard Coulomb potential diverges for Hartree–Fock exchange. CP2K resolves this using the Truncated Coulomb operator (`POTENTIAL_TYPE TRUNCATED` with $R_c = 5.59\text{ \AA} \le L_{\min} / 2$).
2. **Auxiliary Density Matrix Method (ADMM)**:
   - High-accuracy molecular-optimized basis sets (`m-TZV2P-GTH-UZH`) combined with auxiliary fitting basis sets (`cFIT3`) dramatically accelerate the exact exchange matrix construction.
3. **Analytical Forces & Analytical Stress Tensor**:
   - `&ENERGY_CORRECTION` with `ENERGY_FUNCTIONAL DCDFT` evaluates the non-SCF target functional (r2SCAN).
   - `&RESPONSE_SOLVER` solves the coupled-perturbed Z-vector equations, yielding exact analytical nuclear forces and the full $3 \times 3$ stress tensor.

---

## File Overview

- [`cp2k.inp`](cp2k.inp): Main CP2K input file with complete QS, ADMM, and `&ENERGY_CORRECTION` sections.
- [`geom.xyz`](geom.xyz): 192 Cartesian atom coordinates for the 64-water periodic cell.
- [`run.sh`](run.sh): Shell script to run the CP2K calculation.

---

## Running the Calculation

```bash
# Set CP2K executable (default: cp2k.psmp)
export CP2K_COMMAND="mpirun -np 32 cp2k.psmp"

# Execute
bash run.sh
```

