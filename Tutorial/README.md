# YESCAPE Hands-On Tutorials (3-Part Series)

This directory contains the three companion Jupyter Notebook tutorials for the *Phys. Chem. Chem. Phys.* Tutorial Review:

> **A practical guide to density-corrected DFT: from molecules to solids**  
> Minhyeok Lee, Gyumin Kim, Seohyun Cho, Youngsam Kim, Sehun Kim, Byeongjae Kim, Sunwoo Kim, and Eunji Sim  
> *Theoretical and Computational Chemistry Laboratory (TCCL), Department of Chemistry, Yonsei University*  
> Repository: [https://github.com/tcclyonsei/YEScape](https://github.com/tcclyonsei/YEScape)

---

## Quick Start

```bash
# Activate your Python environment with PySCF, dftd4, matplotlib, and Yescape installed
jupyter lab
```

---

## Tutorial Series Overview

### [Part 1: `1_Theory_Error_Decomposition_and_Sensitivity.ipynb`](1_Theory_Error_Decomposition_and_Sensitivity.ipynb)
**Foundations of DC-DFT (Manuscript Section 2 & Figure 3)**
- **Stretched $\text{NaCl}$ Dissociation Curve & Fractional Charge Analysis (Fig. 3a)**: `B3LYP-D4` / `r2SCAN-D4` vs. `D2C-B3LYP` / `D2C-r2SCAN` vs. `CCSD(T)` with Mulliken atomic charge $Q(\text{Na})$ inset.
- **Exact Error Decomposition via Kohn–Sham Inversion (Fig. 3c, d)**: Regularized Wu–Yang inversion (`Yescape.PySCF.KSPies`: `RWY` / `UWY`) on the `CCSD` reference density to separate $\Delta E_F$, $\Delta E_D[n^{\text{DFA}}]$, and $D[n^{\text{HF}}]$.
- **PPLB Condition (Fig. 3b)**: Fractional-charge energy curve of separated $\text{Na}^{+q} + \text{Cl}^{-q}$ ($q \in [-1, +1]$) contrasting convex DFAs against the concave/cusp behavior of HF and exact piecewise-linear theory.
- **Density Sensitivity $S$ (Sec. 2.4–2.5, Fig. 4–5)**: Computing $S = |Y^{\text{DFA}}[n^{\text{DFA}}] - Y^{\text{DFA}}[n^{\text{HF}}]|$ across $\text{Ar}_2$, equilibrium vs. stretched $\text{NaCl}$, $[\text{HO}\cdots\text{Cl}]^-$, and $\text{Cl}^-\cdots\text{ClF}$.

---

### [Part 2: `2_Molecular_D2C_Recipes.ipynb`](2_Molecular_D2C_Recipes.ipynb)
**Practical Molecular Recipes (Manuscript Section 3 & Figure 1)**
- **$\text{D}^2\text{C}$-DFT for the Water Dimer $(\text{H}_2\text{O})_2$ (Sec. 3.1–3.2, Fig. 6c)**: All 14 $\text{D}^2\text{C}$ parameter sets (`damping_params`), comparing `SC-DFT`, `DFT-D4`, `HF-DFT`, `HF-D4(orig)`, and `D2C-DFT` across `PBE`, `r2SCAN`, and `B3LYP`, plus Boys–Bernardi Counterpoise (BSSE) correction.
- **Open-Shell Protocol & `CUHF` (Sec. 3.3, Eq. 8, Fig. 8)**: Diagnosing spin contamination $\Delta\langle\hat{S}^2\rangle > 0.1$ (triplet $\text{O}_2$ vs. doublet $\cdot\text{CN}$ radical) and switching to spin-pure ROHF densities via `Yescape.PySCF.CUHF`.
- **Dual-Basis HF-DFT (Sec. 3.4, Eq. 9–10, Fig. 9)**: Projecting `def2-SVPD` HF densities into `def2-TZVPPD` in a single Fock build (`Yescape.PySCF.dual_basis_dm`) on the water dimer.
- **Pre-Screening with `Yescape.Triage` (Sec. 3.5)**: GFN2-xTB + XGBoost decision bands (`triage_band`), TreeSHAP physical levers (`LEVERS`), element coverage (`classify_coverage`), and generating `run_triage.sh`.
- **Analytic HF-DFT & $\text{D}^2\text{C}$-DFT Forces with [`yescape-grad`](https://github.com/sehun1618/YEScape-Grad) (Sec. 3.6, Eq. 11, Fig. 10–11)**: Computing exact analytic CPHF/Z-vector nuclear forces and geometry optimizations on CPU (`PySCF`) or GPU (`GPU4PySCF`) via `yescape_grad` (`RNSC`, `UNSC`, `.set_dispersion('d2c')`, `geometric_solver`), plus finite-difference & $\text{CO}$ dipole orbital-response verification and external `Q-Chem`/`ORCA` transpilers.

---

### [Part 3: `3_Solid_State_Examples.ipynb`](3_Solid_State_Examples.ipynb)
**Periodic Solid-State Calculations (Manuscript Section 4 & `Examples/2_Solid/`)**
- **Periodic $\text{D}^2\text{C}$ Dispersion Transferability (Sec. 4.1–4.3, Fig. 12)**: Covalent solids (Diamond, Silicon, 3C-SiC) periodic dispersion energies and lattice-constant curves using molecular $\text{D}^2\text{C}$ parameters without recalibration.
- **VASP Two-Step Periodic Workflow (`Examples/2_Solid/1_VASP/`)**: `INCAR.hf` $\to$ `WAVECAR` $\to$ `INCAR.hf_r2scan` (`ALGO = Eigenval`) + `POSCAR` parsing into `Yescape.Structure`.
- **FHI-aims Single-Run & ELSI-Restart Workflow (`Examples/2_Solid/2_FHIAIMS/`)**: `xc hf` + `total_energy_method` + `elsi_restart` (`sc_iter_limit 0`).
- **CP2K Periodic ADMM Exchange, Analytical Forces & AIMD (`Examples/2_Solid/3_CP2K/`, Eq. 12, Fig. 14)**: Truncated Coulomb ($R_c \le L_{\min}/2$), ADMM fitting basis, `&ENERGY_CORRECTION DCDFT`, `&RESPONSE_SOLVER`, and periodic $\text{D}^2\text{C}$ dispersion on the 64-water bulk liquid cell (`192 atoms`).
