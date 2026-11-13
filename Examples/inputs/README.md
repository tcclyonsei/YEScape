# Input examples

Ready-to-run HF-DFT inputs for ORCA, Q-Chem, FHI-aims, VASP, CP2K, and the dftd4 program.
Each directory holds the program inputs and a bash script. Copy the directory to the machine that has the program and run `bash run.sh` (or `bash run_d4.sh`).
Then collect the energies in Python with the corresponding parser.

The molecular jobs use def2-TZVPPD (or MOLOPT-TZV2P for CP2K). The FHI-aims jobs take their basis from the species defaults (`tight` for diamond). To change a structure or a setting, edit [make_inputs.py](make_inputs.py) and rerun it.

| Directory | Program | What it computes |
|---|---|---|
| `H2O/orca-rhf/` | ORCA | RHF (`hf.inp`, writes `hf.gbw`), then PBE, r<sup>2</sup>SCAN and B3LYP on the HF orbitals |
| `H2O/qchem-sp/` | Q-Chem | `DC_DFT = TRUE` energies, one `@@@` job per functional |
| `H2O/qchem-force/` | Q-Chem | analytic HF-r<sup>2</sup>SCAN forces (`JOBTYPE = FORCE`, Z-vector response, serial) |
| `H2O/cp2k-pbe/` | CP2K | Cluster DC-PBE energy and analytical forces via `&RESPONSE_SOLVER`, ADMM acceleration |
| `H2O/dftd4-d2c-r2scan/` | dftd4 | D<sup>2</sup>C-r<sup>2</sup>SCAN dispersion; add it to the HF-r<sup>2</sup>SCAN energy |
| `O2/orca-uhf/` | ORCA | triplet O<sub>2</sub> with a UHF reference |
| `O2/orca-rohf/` | ORCA | the same with an ROHF reference |
| `O2/qchem-uhf/` | Q-Chem | `DC_DFT = TRUE` with `UNRESTRICTED = TRUE` |
| `O2/dftd4-d2c-r2scan/` | dftd4 | D<sup>2</sup>C-r<sup>2</sup>SCAN dispersion for O<sub>2</sub> |
| `bulk_water/cp2k-r2scan/` | CP2K | Periodic bulk liquid water box (192 atoms, 64 H<sub>2</sub>O): DC-r<sup>2</sup>SCAN energy, analytical forces, and analytical stress tensor via ADMM and Truncated Coulomb HF exchange |
| `diamond/fhiaims-crystal/` | FHI-aims | periodic HF (8×8×8 k-points), then r<sup>2</sup>SCAN and PBE on the HF density |
| `diamond/fhiaims-atom/` | FHI-aims | the free C atom (triplet) for the cohesive energy |
| `diamond/vasp-crystal/` | VASP | periodic HF with VASP, then r<sup>2</sup>SCAN and PBE on the HF density |
| `diamond/dftd4-d2c-r2scan/` | dftd4 | periodic D<sup>2</sup>C-r<sup>2</sup>SCAN dispersion from `POSCAR` |

## How the HF-DFT step works in each program

- **ORCA**: every functional reads `hf.gbw` with `MORead` and stops after one SCF cycle (`%scf MaxIter 1 end`), so the functional is evaluated on the HF orbitals. All functional jobs read the same `hf.gbw`, so run `hf.inp` first (`run.sh` does this).
- **Q-Chem**: `DC_DFT = TRUE` converges HF and evaluates `METHOD` on the HF density in the same job.
- **CP2K**: native DC-DFT is supported via the `&ENERGY_CORRECTION` block with `ENERGY_FUNCTIONAL DCDFT`.
  - The base SCF functional is set to pure Hartree–Fock (`&XC &XC_FUNCTIONAL NONE &END &HF FRACTION 1.0 ... &END HF &END XC`).
  - Exact exchange is accelerated using the Auxiliary Density Matrix Method (ADMM, `&AUXILIARY_DENSITY_MATRIX_METHOD`) with auxiliary fitting basis sets (e.g. `cFIT3`, `cpFIT3`).
  - For non-periodic cluster systems, Poisson solver `PERIODIC NONE` with the Martyna–Tuckerman solver and Coulomb potential (`POTENTIAL_TYPE COULOMB`) are used.
  - For periodic systems (PBC), the Truncated Coulomb potential (`POTENTIAL_TYPE TRUNCATED`, $R_c \le L_{\min}/2$) is used for HF exchange to avoid Coulomb divergence in periodic boundary conditions.
  - Coupled-perturbed response equations are solved via `&RESPONSE_SOLVER METHOD MO_SOLVER` to calculate exact **analytical nuclear forces** and **analytical stress tensors** under DC-DFT.
- **FHI-aims**: `xc hf` converges HF, and `total_energy_method` evaluates the functional on the converged HF density in the same run (r<sup>2</sup>SCAN through libxc). The result is the `Total energy post-processed` line.
  - The first functional converges HF and writes the ELSI restart. The others read it and run zero SCF cycles (`sc_iter_limit 0`).
  - A zero-cycle job ends with `SCF cycle not converged`. This is expected, and `run.sh` continues past it.
  - Set `AIMS_SPECIES_DIR` to the species defaults directory (for example `.../species_defaults/defaults_2020/tight`) before running `run.sh`. The script appends the species blocks to each `control.in`.
  - The settings follow the outputs of the periodic DC-DFT paper (Zenodo [10.5281/zenodo.20672303](https://doi.org/10.5281/zenodo.20672303), FHI-aims 230214).
- **VASP**: the calculation proceeds in two steps.
  - Step 1 (`hf/`): converges periodic Hartree–Fock (`LHFCALC = .TRUE.`, `LFOCKACE = .TRUE.`, `AEXX = 1.0`, `LWAVE = .TRUE.`) and outputs `WAVECAR`.
  - Step 2 (`hf_<xc>/`): reads `WAVECAR` (`ISTART = 1`, `LWAVE = .FALSE.`) and evaluates the functional (e.g. `METAGGA = R2SCAN`, `GGA = PE`) with `ALGO = Eigenval` without further SCF cycles.
  - Set `VASP_PP_PATH` to the pseudopotential directory containing element folders before running `run.sh`.
- **dftd4**: `--param s6 s8 a1 a2` sets the D<sup>2</sup>C damping parameters, `--mbdscale` sets s<sub>9</sub>, and `--noedisp` keeps the output to the total. The energy is the `Dispersion energy:` line of `d4.out`. Periodic structures are passed as `POSCAR`.

D<sup>2</sup>C-DFA = E<sup>DFA</sup>[n<sup>HF</sup>] + E<sub>disp</sub>(D<sup>2</sup>C parameters). Use the D<sup>2</sup>C parameters only with HF densities. For self-consistent DFT, use the original D4 parameters (`DispTranspiler(st, xc, 'd4')`).

The diamond cohesive energy per atom is E<sub>coh</sub> = E(C atom) − E(crystal)/2, with both energies taken from the same functional and density. A free atom has no D4 term.

> The FHI-aims parser has been checked against 432 HF-DFT energies of the Zenodo record. The ORCA and Q-Chem parsers have not yet been checked against real program outputs (see the main README, *Status*), so check a first `parse_output()` result against the output file by hand.

D<sup>2</sup>C-DFA = E<sup>DFA</sup>[n<sup>HF</sup>] + E<sub>disp</sub>(D<sup>2</sup>C parameters). Use the D<sup>2</sup>C parameters only with HF densities. For self-consistent DFT, use the original D4 parameters (`DispTranspiler(st, xc, 'd4')`).

The diamond cohesive energy per atom is E<sub>coh</sub> = E(C atom) − E(crystal)/2, with both energies taken from the same functional and density. A free atom has no D4 term.

> The FHI-aims parser has been checked against 432 HF-DFT energies of the Zenodo record. The ORCA and Q-Chem parsers have not yet been checked against real program outputs (see the main README, *Status*), so check a first `parse_output()` result against the output file by hand.
