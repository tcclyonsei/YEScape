# Periodic DC-DFT with VASP (Diamond Crystal)

This directory provides native, ready-to-run VASP input files for performing Density-Corrected DFT (DC-DFT, specifically HF-DFT) on periodic diamond crystal.

---

## Two-Step DC-DFT Recipe

Because standard DFT self-consistently relaxes the electron density, DC-DFT in VASP is executed in two steps:

### Step 1: Converge Periodic Hartree-Fock (`INCAR.hf`)
- `LHFCALC  = .TRUE.`  : Enables exact exchange.
- `LFOCKACE = .TRUE.`  : Uses the Adaptively Compressed Exchange (ACE) algorithm to accelerate the Fock exchange operator.
- `AEXX     = 1.0`     : 100% exact exchange (pure Hartree-Fock).
- `ALDAC    = 0.0`     : Disables LDA correlation.
- `AGGAC    = 0.0`     : Disables GGA correlation.
- `LWAVE    = .TRUE.`  : Saves the converged HF orbitals and density to `WAVECAR`.

### Step 2: Non-SCF DFA Evaluation (`INCAR.hf_r2scan` / `INCAR.hf_pbe`)
- `ISTART   = 1`       : Reads the `WAVECAR` generated in Step 1.
- `ALGO     = Eigenval`: Computes the energy eigenvalues in a single shot **without** relaxing the density.
- `METAGGA  = R2SCAN`  : Evaluates the r2SCAN functional (`LASPH = .TRUE.` enables non-spherical onsite contributions).
- `LWAVE    = .FALSE.` : Prevents overwriting the HF wavefunctions.

---

## File Overview

- [`POSCAR`](POSCAR): Primitive cell of diamond (2 Carbon atoms, $a = 3.567\text{ \AA}$).
- [`KPOINTS`](KPOINTS): $\Gamma$-centered $8 \times 8 \times 8$ Monkhorst-Pack grid.
- [`POTCAR`](POTCAR): PAW PBE Carbon pseudopotential.
- [`INCAR.hf`](INCAR.hf): Step 1 Hartree-Fock parameters.
- [`INCAR.hf_r2scan`](INCAR.hf_r2scan): Step 2 HF-r2SCAN parameters.
- [`INCAR.hf_pbe`](INCAR.hf_pbe): Step 2 HF-PBE parameters.
- [`run.sh`](run.sh): Automation script to run Step 1 followed by Step 2.

---

## Running the Calculation

```bash
# Make sure vasp_std is on PATH or set VASP_COMMAND
export VASP_COMMAND="mpirun -np 16 vasp_std"

# Ensure Carbon POTCAR is in place (or set VASP_PP_PATH)
export VASP_PP_PATH="/path/to/vasp_pseudopotentials"

# Execute
bash run.sh
```

---

## Post-Processing: Cohesive Energy & D2C Dispersion

1. **Total energy per atom**:
   Extract `TOTEN` from `hf_r2scan.out`:
   ```bash
   grep "free  energy" run_hf_r2scan/OUTCAR | tail -n 1
   ```
2. **Cohesive energy**:
   $$E_{\text{coh}} = E(\text{C atom}) - \frac{E(\text{diamond crystal}) + E_{\text{disp}}(\text{D}^2\text{C})}{N_{\text{atom}}}$$
   Molecular $\text{D}^2\text{C}$ parameters transfer directly to periodic solids without recalibration.

