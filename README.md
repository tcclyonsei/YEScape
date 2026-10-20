# DC-DFT Tutorial (`pyDC`)

<<<<<<< HEAD
Companion code for the Tutorial Review:
=======
<<<<<<< HEAD
Companion code for the Tutorial Review
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

> Minhyeok Lee, Gyumin Kim, Seohyun Cho, Youngsam Kim, Sehun Kim, Byeongjae Kim, Sunwoo Kim, and Eunji Sim, *A practical guide to density-corrected DFT: from molecules to solids* (in preparation).

A density functional approximation (DFA) is used twice: once to produce the self-consistent density, and again to evaluate the energy of that density. Density-corrected DFT (DC-DFT) splits the error into a functional error and a density-driven error. In most calculations the density-driven error is small. For stretched bonds, radicals, halogen bonds, water clusters, reaction barriers, and rotational barriers in π-conjugated molecules, however, the choice of density can change the chemical conclusion.

The practical test is to evaluate the same functional on the Hartree–Fock (HF) density and compare the result with the self-consistent one. `pyDC` implements the practical recipes from the tutorial review across molecular and solid-state codes:

<<<<<<< HEAD
- **HF-DFT**: evaluating standard functionals on the HF density, $E^{\text{DFA}}[n^{\text{HF}}]$
- **Density sensitivity**: $S = |E^{\text{DFA}}[n^{\text{DFA}}] - E^{\text{DFA}}[n^{\text{HF}}]|$
- **$\text{D}^2\text{C}$ dispersion**: dispersion corrections calibrated specifically on HF densities
- **Open shells**: ROHF and constrained UHF (CUHF) densities for spin-contaminated radicals
- **Dual-basis HF densities**: 2Z/3Z dual basis for large molecular systems
- **Triage**: predicting density sensitivity prior to electronic structure calculations
- **Periodic HF-DFT**: applying HF-DFT and molecular $\text{D}^2\text{C}$ parameters to crystals and surfaces (FHI-aims and VASP)
=======
- HF-DFT: a functional evaluated on the HF density, E<sup>DFA</sup>[n<sup>HF</sup>]
- Density sensitivity
- D<sup>2</sup>C dispersion
- ROHF densities for spin-contaminated radicals
- Dual-basis densities for large molecules
- Triage before any calculation
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

---

## Contents

| Review section | Topic | `pyDC` implementation |
|---|---|---|
| **2.3** | HF-DFT, $E^{\text{DFA}}[n^{\text{HF}}]$ | `PySCFTranspiler(...).run(xc)` |
| **2.4** | Density sensitivity $S = \|E^{\text{DFA}}[n^{\text{DFA}}] - E^{\text{DFA}}[n^{\text{HF}}]\|$ | `run(xc, sensitivity=True)` $\to$ `result.sensitivity` |
| **3.1** | $\text{D}^2\text{C}$-DFT and HF-DFT-D4 dispersion | `DispTranspiler(st, xc, scheme='d2c' or 'd4')` |
| **3.2** | Basis sets (def2-TZVPPD production, def2-QZVPPD benchmark) | `basis='def2-tzvppd'` |
| **3.3** | Open shells: UHF, ROHF, and constrained UHF (CUHF) | `reference='U'`, `'RO'`, `'CU'` |
| **3.4** | Dual-basis HF densities (e.g. def2-SVPD $\to$ def2-TZVPPD) | `PySCFTranspiler(st, 'def2-svpd', basis2='def2-tzvppd')` |
| **3.5** | Predicting density sensitivity (`chemtriage`) | `TriageTranspiler` |
| **3.6** | External codes and analytic forces | `OrcaTranspiler`, `QChemTranspiler` (incl. forces) |
| **4.1, 4.4** | Periodic HF-DFT in insulators and semiconductors | `FHIAIMSTranspiler`, `VASPTranspiler` |
| **4.2** | Dispersion in solids (molecular $\text{D}^2\text{C}$ transferred without change) | `DispTranspiler(st, xc, scheme='d2c')` |
| **4.3** | Density sensitivity in solids | `run(..., sensitivity=True)` |

---

## Installation

<<<<<<< HEAD
`pyDC` runs on Linux and macOS (or Windows via WSL).
=======
The packages need Linux or macOS. On Windows, use WSL (`wsl --install -d Ubuntu`), because PySCF does not ship Windows builds.
=======
Companion code for the Tutorial Review:

> Minhyeok Lee, Gyumin Kim, Seohyun Cho, Youngsam Kim, Sehun Kim, Byeongjae Kim, Sunwoo Kim, and Eunji Sim, *A practical guide to density-corrected DFT: from molecules to solids* (in preparation).

A density functional approximation (DFA) is used twice: once to produce the self-consistent density, and again to evaluate the energy of that density. Density-corrected DFT (DC-DFT) splits the error into a functional error and a density-driven error. In most calculations the density-driven error is small. For stretched bonds, radicals, halogen bonds, water clusters, reaction barriers, and rotational barriers in π-conjugated molecules, however, the choice of density can change the chemical conclusion.

The practical test is to evaluate the same functional on the Hartree–Fock (HF) density and compare the result with the self-consistent one. `pyDC` implements the practical recipes from the tutorial review across molecular and solid-state codes:

- **HF-DFT**: evaluating standard functionals on the HF density, $E^{\text{DFA}}[n^{\text{HF}}]$
- **Density sensitivity**: $S = |E^{\text{DFA}}[n^{\text{DFA}}] - E^{\text{DFA}}[n^{\text{HF}}]|$
- **$\text{D}^2\text{C}$ dispersion**: dispersion corrections calibrated specifically on HF densities
- **Open shells**: ROHF and constrained UHF (CUHF) densities for spin-contaminated radicals
- **Dual-basis HF densities**: 2Z/3Z dual basis for large molecular systems
- **Triage**: predicting density sensitivity prior to electronic structure calculations
- **Periodic HF-DFT**: applying HF-DFT and molecular $\text{D}^2\text{C}$ parameters to crystals and surfaces (FHI-aims and VASP)

---

## Contents

| Review section | Topic | `pyDC` implementation |
|---|---|---|
| **2.3** | HF-DFT, $E^{\text{DFA}}[n^{\text{HF}}]$ | `PySCFTranspiler(...).run(xc)` |
| **2.4** | Density sensitivity $S = \|E^{\text{DFA}}[n^{\text{DFA}}] - E^{\text{DFA}}[n^{\text{HF}}]\|$ | `run(xc, sensitivity=True)` $\to$ `result.sensitivity` |
| **3.1** | $\text{D}^2\text{C}$-DFT and HF-DFT-D4 dispersion | `DispTranspiler(st, xc, scheme='d2c' or 'd4')` |
| **3.2** | Basis sets (def2-TZVPPD production, def2-QZVPPD benchmark) | `basis='def2-tzvppd'` |
| **3.3** | Open shells: UHF, ROHF, and constrained UHF (CUHF) | `reference='U'`, `'RO'`, `'CU'` |
| **3.4** | Dual-basis HF densities (e.g. def2-SVPD $\to$ def2-TZVPPD) | `PySCFTranspiler(st, 'def2-svpd', basis2='def2-tzvppd')` |
| **3.5** | Predicting density sensitivity (`chemtriage`) | `TriageTranspiler` |
| **3.6** | External codes and analytic forces | `OrcaTranspiler`, `QChemTranspiler` (incl. forces) |
| **4.1, 4.4** | Periodic HF-DFT in insulators and semiconductors | `FHIAIMSTranspiler`, `VASPTranspiler` |
| **4.2** | Dispersion in solids (molecular $\text{D}^2\text{C}$ transferred without change) | `DispTranspiler(st, xc, scheme='d2c')` |
| **4.3** | Density sensitivity in solids | `run(..., sensitivity=True)` |

---

## Installation

`pyDC` runs on Linux and macOS (or Windows via WSL).
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

```bash
git clone https://github.com/Yonsei-Sien/dcdft_tutorial.git
cd dcdft_tutorial
<<<<<<< HEAD
conda env create -f environment.yml      # creates env "pydc": PySCF, dftd4, ASE, pytest
=======
<<<<<<< HEAD
conda env create -f environment.yml      # env "pydc": PySCF, dftd4, ASE, pytest; installs pyDC in editable mode
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
conda activate pydc
pytest                                   # run the test suite
```

<<<<<<< HEAD
External codes (ORCA, Q-Chem, FHI-aims, VASP) are only required when running calculations locally (`mode='run'`). In `mode='write'` (the default for external codes), `pyDC` generates ready-to-run input files and bash scripts that can be copied directly to a computing cluster. `chemtriage` runs in its own lightweight conda environment.

---
=======
ORCA and Q-Chem are only needed for their transpilers, and only in `mode='run'`. chemtriage has its own environment (see [Triage](#triage-before-any-calculation)).
=======
conda env create -f environment.yml      # creates env "pydc": PySCF, dftd4, ASE, pytest
conda activate pydc
pytest                                   # run the test suite
```

External codes (ORCA, Q-Chem, FHI-aims, VASP) are only required when running calculations locally (`mode='run'`). In `mode='write'` (the default for external codes), `pyDC` generates ready-to-run input files and bash scripts that can be copied directly to a computing cluster. `chemtriage` runs in its own lightweight conda environment.

---
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

## Quick start

```python
from pyDC import Structure
from pyDC.Cluster.PySCFTranspiler import PySCFTranspiler
from pyDC.DispTranspiler import DispTranspiler

<<<<<<< HEAD
# 1. Define molecular structure (H2O)
mol = Structure.from_xyz('Examples/structures/H2O.xyz', charge=0, spin=0)
=======
<<<<<<< HEAD
mol = Structure.from_xyz('Examples/structures/H2O.xyz', charge=0, spin=0)   # spin = 2S
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

# 2. Evaluate HF-DFT and self-consistent DFT energies with density sensitivity
res = PySCFTranspiler(mol, basis='def2-tzvppd').run(['r2scan', 'b3lyp'], sensitivity=True)
print(res)                                    # E_HF, HF-DFT energies, SCF energies, S per functional

# 3. Add D2C dispersion correction calibrated on HF densities
e_d2c = res.e_dft['r2scan'] + DispTranspiler(mol, 'r2scan', scheme='d2c').energy()   # Hartree
s_kcal = res.sensitivity['r2scan'] * 627.509474                                      # S in kcal/mol
```

All energies are in Hartree ($E_{\text{h}}$). For reaction energies and barrier heights, combine the energies of each species with their stoichiometric coefficients, and evaluate $S$ for the net reaction quantity.

---

## Practical recommendations from the review

### Molecular calculations (Section 3)

| Step | Recommendation | In `pyDC` |
|---|---|---|
| **Functional** | $\text{D}^2\text{C}-\text{r}^2\text{SCAN}$ by default; $\text{D}^2\text{C}\text{-B3LYP}$ as the hybrid option | `run('r2scan')` + `DispTranspiler(st, 'r2scan', 'd2c')` |
| **Dispersion** | Use $\text{D}^2\text{C}$ parameters with HF densities; use standard D4 parameters with self-consistent densities | `scheme='d2c'` vs `scheme='d4'` |
| **Basis set** | def2-TZVPPD for production, def2-QZVPPD for benchmarks. In smaller basis sets ($\le$ def2-TZVP), basis set incompleteness dominates and $\text{D}^2\text{C}$ loses accuracy | `basis='def2-tzvppd'` |
| **Open shells** | Run UHF first. If the largest spin contamination $\Delta\langle\hat{S}^2\rangle = \langle\hat{S}^2\rangle_{\text{UHF}} - S(S+1)$ in a reaction exceeds 0.1, switch every species to ROHF (or CUHF) | `result.s2`; then `reference='CU'` (or `'RO'`) |
| **Large molecules** | Use 2Z/3Z dual-basis HF densities (def2-SVPD $\to$ def2-TZVPPD), with counterpoise corrections when needed | `basis2='def2-tzvppd'` |
| **Is density relevant?** | Flag $S \ge 2\text{ kcal/mol}$ for small-molecule energetics. For conformers, torsions, and large complexes, compare $S$ with the energy difference at issue | `sensitivity=True`; pre-screen with `TriageTranspiler` |
| **Geometries** | For density-insensitive systems, self-consistent geometries (e.g. from $\text{r}^2\text{SCAN-3c}$) are sufficient | Use standard DFT-optimized coordinates |
| **Forces & Properties** | Obtain forces and dipole moments as derivatives of the HF-DFT energy (analytic or numerical), not as properties of the HF density itself | `QChemTranspiler(..., jobtype='force')` |

<<<<<<< HEAD
=======
Evaluate the functional on the converged HF orbitals with zero further iterations. Even one DFT cycle relaxes the density, and the result is no longer HF-DFT (Section 2.3).
=======
# 1. Define molecular structure (H2O)
mol = Structure.from_xyz('Examples/structures/H2O.xyz', charge=0, spin=0)

# 2. Evaluate HF-DFT and self-consistent DFT energies with density sensitivity
res = PySCFTranspiler(mol, basis='def2-tzvppd').run(['r2scan', 'b3lyp'], sensitivity=True)
print(res)                                    # E_HF, HF-DFT energies, SCF energies, S per functional

# 3. Add D2C dispersion correction calibrated on HF densities
e_d2c = res.e_dft['r2scan'] + DispTranspiler(mol, 'r2scan', scheme='d2c').energy()   # Hartree
s_kcal = res.sensitivity['r2scan'] * 627.509474                                      # S in kcal/mol
```

All energies are in Hartree ($E_{\text{h}}$). For reaction energies and barrier heights, combine the energies of each species with their stoichiometric coefficients, and evaluate $S$ for the net reaction quantity.

---

## Practical recommendations from the review

### Molecular calculations (Section 3)

| Step | Recommendation | In `pyDC` |
|---|---|---|
| **Functional** | $\text{D}^2\text{C}-\text{r}^2\text{SCAN}$ by default; $\text{D}^2\text{C}\text{-B3LYP}$ as the hybrid option | `run('r2scan')` + `DispTranspiler(st, 'r2scan', 'd2c')` |
| **Dispersion** | Use $\text{D}^2\text{C}$ parameters with HF densities; use standard D4 parameters with self-consistent densities | `scheme='d2c'` vs `scheme='d4'` |
| **Basis set** | def2-TZVPPD for production, def2-QZVPPD for benchmarks. In smaller basis sets ($\le$ def2-TZVP), basis set incompleteness dominates and $\text{D}^2\text{C}$ loses accuracy | `basis='def2-tzvppd'` |
| **Open shells** | Run UHF first. If the largest spin contamination $\Delta\langle\hat{S}^2\rangle = \langle\hat{S}^2\rangle_{\text{UHF}} - S(S+1)$ in a reaction exceeds 0.1, switch every species to ROHF (or CUHF) | `result.s2`; then `reference='CU'` (or `'RO'`) |
| **Large molecules** | Use 2Z/3Z dual-basis HF densities (def2-SVPD $\to$ def2-TZVPPD), with counterpoise corrections when needed | `basis2='def2-tzvppd'` |
| **Is density relevant?** | Flag $S \ge 2\text{ kcal/mol}$ for small-molecule energetics. For conformers, torsions, and large complexes, compare $S$ with the energy difference at issue | `sensitivity=True`; pre-screen with `TriageTranspiler` |
| **Geometries** | For density-insensitive systems, self-consistent geometries (e.g. from $\text{r}^2\text{SCAN-3c}$) are sufficient | Use standard DFT-optimized coordinates |
| **Forces & Properties** | Obtain forces and dipole moments as derivatives of the HF-DFT energy (analytic or numerical), not as properties of the HF density itself | `QChemTranspiler(..., jobtype='force')` |

>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
> [!IMPORTANT]
> Evaluate the functional on the converged HF orbitals with **zero further SCF iterations**. Even a single self-consistent DFT cycle relaxes the density, and the result is no longer HF-DFT.

### Periodic calculations (Section 4)

| Step | Recommendation | In `pyDC` |
|---|---|---|
| **Solids & Surfaces** | For crystals and surfaces with a band gap, use $\text{D}^2\text{C}-\text{r}^2\text{SCAN}$ (or $\text{D}^2\text{C}\text{-PBE}$) on a periodic HF density | `FHIAIMSTranspiler` / `VASPTranspiler` + `DispTranspiler` |
| **Dispersion transfer** | The molecular $\text{D}^2\text{C}$ parameters carry over to solids without recalibration | `DispTranspiler(crystal, xc, 'd2c')` |
| **Geometries** | For density-insensitive systems, single-point HF-DFT on geometries from dispersion-corrected self-consistent optimizations (PBE-D4, $\text{r}^2\text{SCAN-3c}$) suffices | Supply cell & coordinates from standard optimizations |
| **Sensitivity flag** | For crystals, the sensitivity flag is relative: the density matters when $S$ rivals the energy difference to be resolved (e.g. between polymorphs) | `sensitivity=True` |

---
<<<<<<< HEAD
=======
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

## Usage

### Structures

<<<<<<< HEAD
`Structure` holds symbols, Cartesian coordinates (Å), `charge`, `spin` ($2S = N_\alpha - N_\beta$), and `lattice` ($3\times3$ vectors in Å for periodic systems):

- `Structure.from_xyz(path, charge=0, spin=0)`: read molecular xyz files.
- `Structure.from_file(path, charge=0, spin=0)`: read any format ASE supports (POSCAR, cif, geometry.in, extended xyz).
=======
<<<<<<< HEAD
`Structure` holds symbols, Cartesian coordinates (Å), `charge`, `spin` (2S = N<sub>α</sub> − N<sub>β</sub>) and, for solids, `lattice`.

- `Structure.from_xyz(path, charge, spin)` reads clusters.
- `Structure.from_file(path, ...)` reads any ASE format (POSCAR, cif, geometry.in, extended xyz).
=======
`Structure` holds symbols, Cartesian coordinates (Å), `charge`, `spin` ($2S = N_\alpha - N_\beta$), and `lattice` ($3\times3$ vectors in Å for periodic systems):

- `Structure.from_xyz(path, charge=0, spin=0)`: read molecular xyz files.
- `Structure.from_file(path, charge=0, spin=0)`: read any format ASE supports (POSCAR, cif, geometry.in, extended xyz).
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

### PySCF: HF-DFT, sensitivity, open shells, dual basis

```python
PySCFTranspiler(st, basis, reference='auto', basis2=None, grids_level=None).run(xc, sensitivity=False)
```

<<<<<<< HEAD
- `reference`: `'R'`, `'U'`, `'RO'`, `'CU'` (constrained UHF), or `'auto'` (R for closed shell, U for open shell).
  - CUHF active space matches open shells, producing identical densities and energies to ROHF without symmetry-breaking.
  - Self-consistent DFT calculations (`sensitivity=True`) automatically apply matching RKS, ROKS, or UKS spin treatments.
=======
<<<<<<< HEAD
- `reference`: `'R'`, `'U'`, `'RO'`, `'CU'` (constrained UHF), or `'auto'` (R for closed shells, U for open shells).
  - The CUHF active space is the set of open shells, so its density and energies equal those of ROHF.
  - Self-consistent DFT for `sensitivity=True` uses the matching spin treatment: RKS, ROKS, or UKS.
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
- `basis2`: secondary basis for dual-basis HF.
  - HF is converged in the smaller `basis`. One Fock matrix is built in `basis2` from that density, diagonalized once, and the DFA is evaluated on the resulting density.
- Returns `HFDFTResult` with:
  - `e_hf`: Hartree–Fock SCF energy ($E_{\text{h}}$)
  - `e_dft[xc]`: $E^{\text{DFA}}[n^{\text{HF}}]$
  - `e_scf[xc]` and `sensitivity[xc]`: populated when `sensitivity=True`
  - `s2`: $\langle\hat{S}^2\rangle$ of the HF reference

### Dispersion: $\text{D}^2\text{C}$ and D4

```python
DispTranspiler(st, 'r2scan', scheme='d2c').energy()     # in-process via dftd4 API (Hartree)
```

- `scheme='d2c'`: uses the calibrated $\text{D}^2\text{C}$ parameters (Lee *et al.*, *JCTC* 2024) for 14 functionals (PBE, PBE0, revPBE, revPBE0, BLYP, B3LYP, TPSS, TPSS0, SCAN, SCAN0, $\text{r}^2\text{SCAN}$, $\text{r}^2\text{SCAN0}$, M06-L, M06).
- `scheme='d4'`: uses the original DFT-D4 parameters (also used for HF-DFT-D4).
- Periodic boundary conditions automatically sum dispersion over neighbouring cells.

### ORCA and Q-Chem: write or run

External transpilers share a common interface (`workdir`, `mode='write'` or `'run'`, `command`):

```python
job = OrcaTranspiler(st, 'def2-TZVPPD', xc=['PBE', 'r2SCAN'], workdir='orca_job', mode='write', nprocs=8)
job.execute()          # writes inputs and run.sh
job.parse_output()     # parses outputs into HFDFTResult
```

- **ORCA** (`reference='R'`, `'U'`, `'RO'`):
  - `hf.inp` converges HF and writes `hf.gbw`.
  - Functional jobs read `hf.gbw` (`MORead`) and evaluate the energy with zero further cycles (`%scf MaxIter 1 end`).
- **Q-Chem** (`reference='R'`, `'U'`):
  - Uses native `DC_DFT = TRUE`.
  - `jobtype='force'` provides analytic HF-DFT gradients and forces (`result.gradient`, `result.forces` in Hartree/Bohr) via coupled-perturbed response.

### Periodic HF-DFT with FHI-aims and VASP

#### FHI-aims

<<<<<<< HEAD
=======
chemtriage pins its own dependencies, so it lives in a separate environment, and `pyDC` calls its `predict.py`:
=======
- `reference`: `'R'`, `'U'`, `'RO'`, `'CU'` (constrained UHF), or `'auto'` (R for closed shell, U for open shell).
  - CUHF active space matches open shells, producing identical densities and energies to ROHF without symmetry-breaking.
  - Self-consistent DFT calculations (`sensitivity=True`) automatically apply matching RKS, ROKS, or UKS spin treatments.
- `basis2`: secondary basis for dual-basis HF.
  - HF is converged in the smaller `basis`. One Fock matrix is built in `basis2` from that density, diagonalized once, and the DFA is evaluated on the resulting density.
- Returns `HFDFTResult` with:
  - `e_hf`: Hartree–Fock SCF energy ($E_{\text{h}}$)
  - `e_dft[xc]`: $E^{\text{DFA}}[n^{\text{HF}}]$
  - `e_scf[xc]` and `sensitivity[xc]`: populated when `sensitivity=True`
  - `s2`: $\langle\hat{S}^2\rangle$ of the HF reference

### Dispersion: $\text{D}^2\text{C}$ and D4

```python
DispTranspiler(st, 'r2scan', scheme='d2c').energy()     # in-process via dftd4 API (Hartree)
```

- `scheme='d2c'`: uses the calibrated $\text{D}^2\text{C}$ parameters (Lee *et al.*, *JCTC* 2024) for 14 functionals (PBE, PBE0, revPBE, revPBE0, BLYP, B3LYP, TPSS, TPSS0, SCAN, SCAN0, $\text{r}^2\text{SCAN}$, $\text{r}^2\text{SCAN0}$, M06-L, M06).
- `scheme='d4'`: uses the original DFT-D4 parameters (also used for HF-DFT-D4).
- Periodic boundary conditions automatically sum dispersion over neighbouring cells.

### ORCA and Q-Chem: write or run

External transpilers share a common interface (`workdir`, `mode='write'` or `'run'`, `command`):

```python
job = OrcaTranspiler(st, 'def2-TZVPPD', xc=['PBE', 'r2SCAN'], workdir='orca_job', mode='write', nprocs=8)
job.execute()          # writes inputs and run.sh
job.parse_output()     # parses outputs into HFDFTResult
```

- **ORCA** (`reference='R'`, `'U'`, `'RO'`):
  - `hf.inp` converges HF and writes `hf.gbw`.
  - Functional jobs read `hf.gbw` (`MORead`) and evaluate the energy with zero further cycles (`%scf MaxIter 1 end`).
- **Q-Chem** (`reference='R'`, `'U'`):
  - Uses native `DC_DFT = TRUE`.
  - `jobtype='force'` provides analytic HF-DFT gradients and forces (`result.gradient`, `result.forces` in Hartree/Bohr) via coupled-perturbed response.

### Periodic HF-DFT with FHI-aims and VASP

#### FHI-aims

>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
```python
from pyDC.PBC.FHIAIMSTranspiler import FHIAIMSTranspiler

job = FHIAIMSTranspiler(diamond, ['r2scan', 'pbe'], species_dir='$AIMS_SPECIES_DIR',
                        k_grid=(8, 8, 8), occupation='gaussian 0.1', workdir='aims_diamond', mode='write')
job.execute()          # writes geometry.in, control.hf_<xc>.in, run.sh
res = job.parse_output()
e_d2c = res.e_dft['r2scan'] + DispTranspiler(diamond, 'r2scan', 'd2c').energy()
```

- With `xc hf`, FHI-aims evaluates the functional on the converged HF density via `total_energy_method`.
- With multiple functionals, the first job converges HF and writes the ELSI restart; subsequent jobs read the restart with `sc_iter_limit 0` (`reuse_hf=True`).

#### VASP

```python
from pyDC.PBC.VASPTranspiler import VASPTranspiler

job = VASPTranspiler(diamond, ['r2scan', 'pbe'], k_grid=(8, 8, 8), encut=600,
                     potcar_dir='$VASP_PP_PATH', workdir='vasp_diamond', mode='write')
job.execute()          # writes POSCAR, KPOINTS, INCAR.*, run.sh
res = job.parse_output()
e_d2c = res.e_dft['r2scan'] + DispTranspiler(diamond, 'r2scan', 'd2c').energy()
```

- **Step 1 (HF)**: converges periodic Hartree–Fock with exact exchange (`LHFCALC = .TRUE.`, `LFOCKACE = .TRUE.`, `AEXX = 1.0`, `LWAVE = .TRUE.`) and outputs `WAVECAR`.
- **Step 2 (post-HF DFA)**: reads `WAVECAR` (`ISTART = 1`, `LWAVE = .FALSE.`) and evaluates the chosen DFA (e.g. `METAGGA = R2SCAN`, `GGA = PE`) with `ALGO = Eigenval` without further SCF cycles.
- Automatically handles POTCAR generation, spin polarization (`ISPIN = 2`, `NUPDOWN = 2S`), Gamma-centered k-point grids, and density sensitivity (`sensitivity=True`).

### Pre-screening with `chemtriage` (Section 3.5)

[chemtriage](https://github.com/mhyeok1/triage) predicts reaction density sensitivity $S$ (kcal/mol) from GFN2-xTB descriptors prior to any DFT calculation:
<<<<<<< HEAD
=======
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

```bash
git clone https://github.com/mhyeok1/triage.git ~/triage
conda env create -f ~/triage/environment.yml          # env "dsxtb"
```

```python
from pyDC.TriageTranspiler import TriageTranspiler
<<<<<<< HEAD

=======
<<<<<<< HEAD
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
res = TriageTranspiler([(f2, -1), (f, 2)], '~/triage', mode='run',
                       command='~/miniforge3/envs/dsxtb/bin/python').execute()
print(res.S, res.tier, res.flagged)   # flagged if S >= 2 kcal/mol
```

---

## Hands-on tutorial notebook

[Tutorial/D2C-DFT_tutorial.ipynb](Tutorial/D2C-DFT_tutorial.ipynb) walks step-by-step through:
1. Self-consistent DFT calculations
2. Evaluating functionals on the HF density ($E^{\text{DFA}}[n^{\text{HF}}]$)
3. Computing density sensitivity $S$
4. Comparing standard D4 against $\text{D}^2\text{C}$ dispersion

Tested on the halogen bond $\text{Cl}^- \cdots \text{ClF}$ (density-sensitive) and $\text{Ar}_2$ (pure dispersion).

---

## Examples

| Script | Topic |
|---|---|
| [Examples/1_Cluster/1_PySCF.py](Examples/1_Cluster/1_PySCF.py) | HF-DFT with density sensitivity, open-shell references (U/RO/CU) for $\text{O}_2$, dual basis |
| [Examples/1_Cluster/2_ORCA.py](Examples/1_Cluster/2_ORCA.py) | ORCA inputs and write/run modes |
| [Examples/1_Cluster/3_QCHEM.py](Examples/1_Cluster/3_QCHEM.py) | Q-Chem DC-DFT energies and analytic HF-DFT nuclear forces |
| [Examples/2_Solid/1_VASP.py](Examples/2_Solid/1_VASP.py) | Periodic HF-DFT and $\text{D}^2\text{C}$ cohesive energy of diamond with VASP |
| [Examples/2_Solid/2_FHIAIMS.py](Examples/2_Solid/2_FHIAIMS.py) | Periodic HF-DFT and $\text{D}^2\text{C}$ cohesive energy of diamond with FHI-aims |
| [Examples/3_Dispersion.py](Examples/3_Dispersion.py) | Comparison of HF-DFT, HF-DFT-D4, and $\text{D}^2\text{C}$-DFT |
| [Examples/4_Triage.py](Examples/4_Triage.py) | `chemtriage` prediction for $\text{F}_2 \to 2\text{F}\cdot$ |
| [Examples/inputs/](Examples/inputs/) | Ready-to-run ORCA, Q-Chem, FHI-aims, VASP, and dftd4 input examples |

---

## Validation

The test suite (`pytest`) verifies implementations against published and benchmark data:

- **CUHF**: CUHF/6-31G energies of $\text{O}_2$, $\text{CN}$, and $\text{CO}^+$ match reference values by Tsuchimochi; CUHF and ROHF give identical HF-DFT energies.
- **Dual basis**: reproduces SI values of Kim *et al.* (*JPCL* 2025) to $10^{-8}\,E_{\text{h}}$.
- **$\text{D}^2\text{C}$ and D4**: 10 `d4.out` energies of the Zenodo dataset ([10.5281/zenodo.20672303](https://doi.org/10.5281/zenodo.20672303)) reproduced to $10^{-8}\,E_{\text{h}}$.
- **Density sensitivity**: $S = 0$ for HF; $E^{\text{DFA}}[n^{\text{DFA}}] \le E^{\text{DFA}}[n^{\text{HF}}]$ confirmed across closed- and open-shell systems.
- **FHI-aims**: settings reproduce Zenodo 230214 outputs; parser tested across 432 crystal and molecular calculations.
- **VASP**: validated input generation (`LHFCALC` + `LFOCKACE` HF step, `ISTART=1` + `ALGO=Eigenval` post-HF step), KPOINTS, POSCAR, POTCAR concatenation, and OUTCAR/OSZICAR energy parsers.
- **`chemtriage`**: predictions verified against direct standalone executions.

---

## Repository layout

```text
pyDC/
  base.py                 HFDFTResult, BashTranspiler (write/run modes)
  struc2input.py          Structure container (xyz, POSCAR, geometry.in)
  DispTranspiler.py       D2C and D4 dispersion corrections (dftd4 API)
  TriageTranspiler.py     chemtriage pre-screening wrapper
  Cluster/                PySCF (in-process, CUHF, dual basis), ORCA, Q-Chem
  PBC/                    FHIAIMSTranspiler, VASPTranspiler (periodic HF-DFT)
Tutorial/                 D2C-DFT tutorial notebook (PySCF)
Examples/                 scripts, structures, and input examples
tests/                    pytest test suite
```

<<<<<<< HEAD
---

=======
=======

res = TriageTranspiler([(f2, -1), (f, 2)], '~/triage', mode='run',
                       command='~/miniforge3/envs/dsxtb/bin/python').execute()
print(res.S, res.tier, res.flagged)   # flagged if S >= 2 kcal/mol
```

---

## Hands-on tutorial notebook

[Tutorial/D2C-DFT_tutorial.ipynb](Tutorial/D2C-DFT_tutorial.ipynb) walks step-by-step through:
1. Self-consistent DFT calculations
2. Evaluating functionals on the HF density ($E^{\text{DFA}}[n^{\text{HF}}]$)
3. Computing density sensitivity $S$
4. Comparing standard D4 against $\text{D}^2\text{C}$ dispersion

Tested on the halogen bond $\text{Cl}^- \cdots \text{ClF}$ (density-sensitive) and $\text{Ar}_2$ (pure dispersion).

---

## Examples

| Script | Topic |
|---|---|
| [Examples/1_Cluster/1_PySCF.py](Examples/1_Cluster/1_PySCF.py) | HF-DFT with density sensitivity, open-shell references (U/RO/CU) for $\text{O}_2$, dual basis |
| [Examples/1_Cluster/2_ORCA.py](Examples/1_Cluster/2_ORCA.py) | ORCA inputs and write/run modes |
| [Examples/1_Cluster/3_QCHEM.py](Examples/1_Cluster/3_QCHEM.py) | Q-Chem DC-DFT energies and analytic HF-DFT nuclear forces |
| [Examples/2_Solid/1_VASP.py](Examples/2_Solid/1_VASP.py) | Periodic HF-DFT and $\text{D}^2\text{C}$ cohesive energy of diamond with VASP |
| [Examples/2_Solid/2_FHIAIMS.py](Examples/2_Solid/2_FHIAIMS.py) | Periodic HF-DFT and $\text{D}^2\text{C}$ cohesive energy of diamond with FHI-aims |
| [Examples/3_Dispersion.py](Examples/3_Dispersion.py) | Comparison of HF-DFT, HF-DFT-D4, and $\text{D}^2\text{C}$-DFT |
| [Examples/4_Triage.py](Examples/4_Triage.py) | `chemtriage` prediction for $\text{F}_2 \to 2\text{F}\cdot$ |
| [Examples/inputs/](Examples/inputs/) | Ready-to-run ORCA, Q-Chem, FHI-aims, VASP, and dftd4 input examples |

---

## Validation

The test suite (`pytest`) verifies implementations against published and benchmark data:

- **CUHF**: CUHF/6-31G energies of $\text{O}_2$, $\text{CN}$, and $\text{CO}^+$ match reference values by Tsuchimochi; CUHF and ROHF give identical HF-DFT energies.
- **Dual basis**: reproduces SI values of Kim *et al.* (*JPCL* 2025) to $10^{-8}\,E_{\text{h}}$.
- **$\text{D}^2\text{C}$ and D4**: 10 `d4.out` energies of the Zenodo dataset ([10.5281/zenodo.20672303](https://doi.org/10.5281/zenodo.20672303)) reproduced to $10^{-8}\,E_{\text{h}}$.
- **Density sensitivity**: $S = 0$ for HF; $E^{\text{DFA}}[n^{\text{DFA}}] \le E^{\text{DFA}}[n^{\text{HF}}]$ confirmed across closed- and open-shell systems.
- **FHI-aims**: settings reproduce Zenodo 230214 outputs; parser tested across 432 crystal and molecular calculations.
- **VASP**: validated input generation (`LHFCALC` + `LFOCKACE` HF step, `ISTART=1` + `ALGO=Eigenval` post-HF step), KPOINTS, POSCAR, POTCAR concatenation, and OUTCAR/OSZICAR energy parsers.
- **`chemtriage`**: predictions verified against direct standalone executions.

---

## Repository layout

```text
pyDC/
  base.py                 HFDFTResult, BashTranspiler (write/run modes)
  struc2input.py          Structure container (xyz, POSCAR, geometry.in)
  DispTranspiler.py       D2C and D4 dispersion corrections (dftd4 API)
  TriageTranspiler.py     chemtriage pre-screening wrapper
  Cluster/                PySCF (in-process, CUHF, dual basis), ORCA, Q-Chem
  PBC/                    FHIAIMSTranspiler, VASPTranspiler (periodic HF-DFT)
Tutorial/                 D2C-DFT tutorial notebook (PySCF)
Examples/                 scripts, structures, and input examples
tests/                    pytest test suite
```

---

>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
## Status

| Component | State |
|---|---|
<<<<<<< HEAD
| PySCF: HF-DFT, R/U/RO/CU, dual basis, sensitivity | Done, validated |
| $\text{D}^2\text{C}$ / D4 dispersion | Done, validated against Zenodo reference |
| `chemtriage` pre-screening integration | Done |
| ORCA, Q-Chem (energies; Q-Chem forces) | Inputs done, test validated |
| Periodic HF-DFT with FHI-aims | Done, validated against Zenodo outputs |
| Periodic HF-DFT with VASP | Done, validated |
| PySCF analytic HF-DFT forces, GPU4PySCF | Planned |

---
=======
<<<<<<< HEAD
| PySCF: HF-DFT, R/U/RO/CU, dual basis, sensitivity | done, validated |
| D<sup>2</sup>C / D4 | done, validated against Zenodo d4.out |
| chemtriage integration | done |
| ORCA, Q-Chem (energies; Q-Chem forces) | inputs done; parsers pending a check against real outputs |
| Periodic HF-DFT (FHI-aims, VASP, CP2K) | in progress |
| PySCF analytic HF-DFT forces, GPU4PySCF | planned |
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

## References

- E. Sim, S. Song, S. Vuckovic and K. Burke, *J. Am. Chem. Soc.* **144**, 6625–6639 (2022): DC-DFT review.
- M. Lee, S. Cho, S. Song, K. Burke and E. Sim, *J. Chem. Theory Comput.* **20**, 7155–7167 (2024): $\text{D}^2\text{C}$-DFT.
- H. Yu, S. Song, S. Nam, K. Burke and E. Sim, *J. Phys. Chem. Lett.* **14**, 9230–9237 (2023): ROHF densities for open shells.
- Y. Kim, S. Cho, S. Song, K. Burke and E. Sim, *J. Phys. Chem. Lett.* **16**, 939–947 (2025): dual-basis HF-DFT.
- Y. Kim, S. Song, M. Sogal, K. Burke and E. Sim, *Phys. Rev. Lett.* **137**, 066401 (2026): periodic DC-DFT.
- B. Kim and E. Sim, *unpublished work*: periodic HF-DFT in VASP.
- M. Lee, *chemtriage: predicting density sensitivity from GFN2-xTB descriptors*, [github.com/mhyeok1/triage](https://github.com/mhyeok1/triage) (2026).
- T. Tsuchimochi and G. E. Scuseria, *J. Chem. Phys.* **133**, 141102 (2010); **134**, 064101 (2011): CUHF.
<<<<<<< HEAD
=======
- B. Rana, M. P. Coons and J. M. Herbert, *J. Phys. Chem. Lett.* **13**, 5275 (2022): DC-DFT and analytic gradients in Q-Chem.
- E. Caldeweyher *et al.*, *J. Chem. Phys.* **150**, 154122 (2019): D4.
=======
| PySCF: HF-DFT, R/U/RO/CU, dual basis, sensitivity | Done, validated |
| $\text{D}^2\text{C}$ / D4 dispersion | Done, validated against Zenodo reference |
| `chemtriage` pre-screening integration | Done |
| ORCA, Q-Chem (energies; Q-Chem forces) | Inputs done, test validated |
| Periodic HF-DFT with FHI-aims | Done, validated against Zenodo outputs |
| Periodic HF-DFT with VASP | Done, validated |
| PySCF analytic HF-DFT forces, GPU4PySCF | Planned |

---

## References

- E. Sim, S. Song, S. Vuckovic and K. Burke, *J. Am. Chem. Soc.* **144**, 6625–6639 (2022): DC-DFT review.
- M. Lee, S. Cho, S. Song, K. Burke and E. Sim, *J. Chem. Theory Comput.* **20**, 7155–7167 (2024): $\text{D}^2\text{C}$-DFT.
- H. Yu, S. Song, S. Nam, K. Burke and E. Sim, *J. Phys. Chem. Lett.* **14**, 9230–9237 (2023): ROHF densities for open shells.
- Y. Kim, S. Cho, S. Song, K. Burke and E. Sim, *J. Phys. Chem. Lett.* **16**, 939–947 (2025): dual-basis HF-DFT.
- Y. Kim, S. Song, M. Sogal, K. Burke and E. Sim, *Phys. Rev. Lett.* **137**, 066401 (2026): periodic DC-DFT.
- B. Kim and E. Sim, *unpublished work*: periodic HF-DFT in VASP.
- M. Lee, *chemtriage: predicting density sensitivity from GFN2-xTB descriptors*, [github.com/mhyeok1/triage](https://github.com/mhyeok1/triage) (2026).
- T. Tsuchimochi and G. E. Scuseria, *J. Chem. Phys.* **133**, 141102 (2010); **134**, 064101 (2011): CUHF.
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)
- B. Rana, M. P. Coons and J. M. Herbert, *J. Phys. Chem. Lett.* **13**, 5275–5283 (2022): DC-DFT and analytic gradients in Q-Chem.
- E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C. Bannwarth and S. Grimme, *J. Chem. Phys.* **150**, 154122 (2019): DFT-D4.

---
<<<<<<< HEAD
=======
>>>>>>> 7bb0d61 (VASP and FHI-AIMS Added)
>>>>>>> 4fa291a (VASP and FHI-AIMS Added)

## License

Apache License 2.0, see [LICENSE](LICENSE).
