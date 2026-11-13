# Periodic DC-DFT with FHI-aims (Diamond Crystal)

This directory provides native, ready-to-run FHI-aims input files for periodic DC-DFT (HF-DFT) on diamond crystal.

---

## Single-Run Non-SCF Evaluation in FHI-aims

Unlike codes requiring two separate runs, FHI-aims converges the periodic Hartree–Fock wavefunction and immediately evaluates the non-self-consistent target functional on that density within a single execution:

- `xc hf` : Converges periodic Hartree–Fock using numeric atom-centered orbitals (NAOs).
- `total_energy_method libxc MGGA_X_R2SCAN+MGGA_C_R2SCAN` : Evaluates r2SCAN on the converged HF density without further SCF relaxation.
- `k_grid 8 8 8` : Regular $\mathbf{k}$-point grid.
- `elsi_restart read_and_write 500` : Enables ELSI restart for rapid re-evaluation or multi-functional runs.

---

## File Overview

- [`geometry.in`](geometry.in): Periodic diamond primitive cell (2 atoms).
- [`control.hf_r2scan.in`](control.hf_r2scan.in): Control parameters for HF + r2SCAN.
- [`control.hf_pbe.in`](control.hf_pbe.in): Control parameters for HF + PBE.
- [`run.sh`](run.sh): Execution script that appends species basis sets (`AIMS_SPECIES_DIR`) and runs FHI-aims.

---

## Running the Calculation

```bash
# Set path to FHI-aims species defaults (e.g. tight defaults)
export AIMS_SPECIES_DIR="/path/to/fhi-aims/species_defaults/defaults_2020/tight"

# Set executable (default: aims.x)
export AIMS_COMMAND="mpirun -np 16 aims.x"

# Run
bash run.sh
```

---

## Extracting Energies

The HF-DFT energy is printed at the end of the output under:
```text
| Total energy of the DFT / HF SCF calculation : ... eV
| Total energy post-processed                  : ... eV
```
The post-processed value is the exact $E^{\text{DFA}}[n^{\text{HF}}]$ energy.

