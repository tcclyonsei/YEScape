# Periodic HF-DFT in Solids (VASP, FHI-aims & CP2K)

This directory provides examples for performing HF-DFT (DC-DFT) calculations in periodic boundary condition (PBC) systems—such as solids, surfaces, and condensed phases—using native VASP, FHI-aims, and CP2K setups.

> [!NOTE]
> The `Yescape` package itself focuses on molecular and cluster electronic structure extensions and transpilers (`Yescape.PySCF`, `Yescape.Transpile.Orca`, `Yescape.Transpile.QChem`, `Yescape.Transpile.Disp`, `Yescape.Triage`).
> For periodic calculations (solids, surfaces, condensed phases), users can perform DC-DFT calculations directly using each code's native capabilities without relying on `Yescape` transpilers, following the workflows and recipes documented below.

---

## 1. VASP Calculation Guide ([1_VASP/](1_VASP/))

In VASP, a **two-step workflow** is employed to evaluate the target functional non-self-consistently on the converged HF density without further SCF iterations.

### Step 1: Periodic Hartree-Fock Calculation (`INCAR.hf`)
Enable exact exchange (100%) and write converged wavefunctions to `WAVECAR`:

```fortran
SYSTEM   = diamond_hf
NSW      = 0
EDIFF    = 1e-06
NELM     = 500
ENCUT    = 600
ISMEAR   = 0
SIGMA    = 0.05
LWAVE    = .TRUE.      # Write HF wavefunctions to WAVECAR
LCHARG   = .FALSE.

# Hartree-Fock Exact Exchange
LHFCALC  = .TRUE.      # Enable Hartree-Fock
LFOCKACE = .TRUE.      # Accelerate Fock matrix construction via ACE
AEXX     = 1.0         # 100% Exact Exchange
ALDAC    = 0.0         # Exclude LDA correlation
AGGAC    = 0.0         # Exclude GGA correlation
```

### Step 2: Non-SCF DFA Evaluation on HF Density (`INCAR.hf_r2scan`)
Read the `WAVECAR` from Step 1 and evaluate eigenvalues and total energy with `ALGO = Eigenval` without further electron density relaxation:

```fortran
SYSTEM   = diamond_hf_r2scan
NSW      = 0
EDIFF    = 1e-06
NELM     = 500
ENCUT    = 600
ISMEAR   = 0
SIGMA    = 0.05
LWAVE    = .FALSE.     # Prevent overwriting wavefunctions
LCHARG   = .FALSE.

# Non-SCF evaluation on HF density
ISTART   = 1           # Read WAVECAR from Step 1
ALGO     = Eigenval    # Single-shot eigenvalue/energy evaluation without SCF cycles
METAGGA  = R2SCAN      # Specify target functional (or GGA = PE for PBE)
LASPH    = .TRUE.
```

---

## 2. FHI-aims Calculation Guide ([2_FHIAIMS/](2_FHIAIMS/))

FHI-aims utilizes numeric atom-centered orbitals (NAO) with native `xc hf` and `total_energy_method` keywords in a single run or via ELSI Restart.

### Step 1: HF Calculation and Post-Processed Functional Evaluation (`control.hf_r2scan.in`)
```text
xc hf
total_energy_method libxc MGGA_X_R2SCAN+MGGA_C_R2SCAN
k_grid 8 8 8
sc_iter_limit 300
sc_accuracy_rho 1
sc_accuracy_etot 1e-06
occupation_type gaussian 0.1
override_illconditioning .true.
elsi_restart read_and_write 500
```
- The HF-r<sup>2</sup>SCAN energy is directly obtained from the `| Total energy post-processed : ... eV` line in the output file.

### Step 2: Reusing HF Orbitals via ELSI Restart for Multiple Functionals
When evaluating additional functionals (e.g. PBE) on the same HF density, set `sc_iter_limit 0` to reuse the previous ELSI restart without relaxing the density:
```text
xc hf
total_energy_method pbe
k_grid 8 8 8
sc_iter_limit 0
override_illconditioning .true.
elsi_restart read_and_write 500
```

---

## 3. CP2K Periodic Calculation Guide ([3_CP2K/](3_CP2K/))

CP2K uses the Gaussian and Plane Waves (GPW) dual basis approach with native support for DC-DFT (`&ENERGY_CORRECTION`) and coupled-perturbed response theory (`&RESPONSE_SOLVER`).
Crucially, under periodic boundary conditions (PBC), CP2K can compute not only DC-DFT total energies, but also exact **analytical atomic forces** and the **analytical stress tensor**, making it ideal for structural relaxation and ab initio molecular dynamics (AIMD) of solids, surfaces, and liquids.

### Key Periodic DC-DFT Settings (`input.inp`):

1. **Truncated Coulomb Potential for Periodic HF Exchange**:
   In periodic systems, a Truncated Coulomb interaction is used for 100% Hartree-Fock exchange to eliminate long-range Coulomb divergence in periodic boundary conditions. The cutoff radius ($R_c$) is typically set to less than or equal to half the shortest box dimension ($R_c \le L_{\min}/2$):
   ```fortran
   &XC
     &XC_FUNCTIONAL NONE
     &END XC_FUNCTIONAL
     &HF
       FRACTION 1.0
       &INTERACTION_POTENTIAL
         POTENTIAL_TYPE TRUNCATED
         CUTOFF_RADIUS 5.59       # <= L/2 (e.g. ~5.6 A for a 12.4 A cubic cell)
         T_C_G_DATA t_c_g.dat
       &END INTERACTION_POTENTIAL
       &MEMORY
         EPS_STORAGE_SCALING 0.1
         MAX_MEMORY 10000
       &END MEMORY
     &END HF
   &END XC
   ```

2. **ADMM (Auxiliary Density Matrix Method) Exchange Acceleration**:
   Exact exchange is accelerated by tens of times by projecting onto auxiliary fitting basis sets (`cFIT3`, `cpFIT3`, etc.):
   ```fortran
   &AUXILIARY_DENSITY_MATRIX_METHOD
     METHOD BASIS_PROJECTION
     ADMM_PURIFICATION_METHOD MO_DIAG
   &END AUXILIARY_DENSITY_MATRIX_METHOD
   ```

3. **Non-SCF Post-Evaluation (`&ENERGY_CORRECTION`)**:
   Evaluates the DC-DFT corrected energy on the converged HF density:
   ```fortran
   &ENERGY_CORRECTION
     ENERGY_FUNCTIONAL DCDFT
     &XC
       &XC_FUNCTIONAL
         &XC
           FUNCTIONAL MGGA_X_R2SCAN
         &END XC
         &XC
           FUNCTIONAL MGGA_C_R2SCAN
         &END XC
       &END XC_FUNCTIONAL
     &END XC
   &END ENERGY_CORRECTION
   ```

4. **Analytical Forces and Stress Tensor (`&RESPONSE_SOLVER`)**:
   Solves the Z-vector response equations for exact first derivatives of the DC-DFT energy with respect to nuclear coordinates and lattice vectors:
   ```fortran
   &RESPONSE_SOLVER
     METHOD MO_SOLVER
     &MO_SOLVER
       EPS_CONV 1.0E-5
       MAX_ITER 50
     &END MO_SOLVER
   &END RESPONSE_SOLVER
   ```
   - Setting `RUN_TYPE ENERGY_FORCE` in `&GLOBAL` alongside `&PRINT &FORCES` and `&STRESS_TENSOR` prints atom-resolved force vectors and the $3\times3$ stress tensor based on the HF density.

---

## 4. $\text{D}^2\text{C}$ Dispersion Corrections in Periodic Solids

As established in Lee *et al.* (*JCTC* 2024) and Kim *et al.* (*PRL* 2026), **molecular $\text{D}^2\text{C}$ parameters transfer directly to periodic solid-state systems without any recalibration**.

### Diamond Cohesive Energy Formula:
$$E_{\text{coh}} = E_{\text{free atom}} - \frac{E_{\text{crystal}} + E_{\text{disp}}(\text{D}^2\text{C})}{N_{\text{atom}}}$$

- $E_{\text{free atom}}$: Energy of an isolated Carbon atom (spin multiplicity $2S+1=3$; in plane-wave codes like VASP, calculated in a sufficiently large vacuum box of $15\,\text{Å}$ with $\Gamma$-only $1\times1\times1$ k-point)
- $E_{\text{crystal}}$: HF-DFT energy of the diamond unit cell (containing 2 atoms, $N_{\text{atom}}=2$)
- $E_{\text{disp}}(\text{D}^2\text{C})$: Periodic DFT-D4 dispersion energy evaluated using $\text{D}^2\text{C}$ parameters (the isolated atom dispersion energy is zero)
- $E_{\text{coh}} > 0$ indicates a bound state, using $1\,\text{Hartree} = 27.2113845\,\text{eV}$ conversion factor.


