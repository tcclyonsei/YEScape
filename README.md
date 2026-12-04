<p align="center">
  <img src="Logo.png" alt="YESCAPE Logo" width="180">
</p>

# YESCAPE: Yonsei Electronic Structure Calculations and Property Evaluation

**YESCAPE** (imported in Python as `Yescape`) is a modular electronic structure calculation, workflow transpilation, and property evaluation suite developed at the **Theoretical & Computational Chemistry Laboratory (TCCL), Yonsei University**.

Designed as an extensible, ASE-inspired laboratory framework, `Yescape` integrates in-house quantum chemical methods, Kohn–Sham inversion toolkits, input/output workflow transpilers for external quantum chemistry packages, machine-learned reaction diagnostics, and automated chemical reaction space samplers.

---

## 1. Package Architecture

```text
YESCAPE/
├── Yescape/                     # Core Python package (import Yescape)
│   ├── __init__.py              # Top-level exports & aliases (KSPies, Dand, Transpiler)
│   ├── struc2input.py           # Universal Structure container (XYZ, POSCAR, FHI-aims, ASE, PySCF)
│   ├── base.py                  # Shared result containers and BashTranspiler runner
│   ├── PySCF/                   # PySCF electronic structure extensions
│   │   ├── cuhf.py              # Constrained-UHF (CUHF) for open-shell systems without spin contamination
│   │   ├── dbhf.py              # Dual-basis Hartree-Fock (DBHF) density projection (dual_basis_dm)
│   │   └── KSPies/              # Kohn-Sham Python-based Inversion Evaluation Software (RWY, UWY, RZMP, UZMP)
│   ├── Transpile/               # External code workflow transpilers and dispersion engines
│   │   ├── Orca.py              # Orca transpiler (MORead non-SCF workflow)
│   │   ├── QChem.py             # QChem transpiler (DC_DFT = TRUE energies & analytic forces)
│   │   └── Disp.py              # Disp transpiler (DFT-D4 and D2C-DFT dispersion)
│   ├── Triage/                  # First-class reaction triage subpackage (backed by external/triage)
│   │   ├── __init__.py          # Callable subpackage & dynamic module proxy to external/triage
│   │   └── core.py              # Triage runner, TreeSHAP parser, coverage & band utilities, WebUI launcher
│   └── Dandelion/               # Automated chemical reaction space sampler (aliased as Yescape.Dand)
│       ├── __init__.py          # Callable subpackage & dynamic module proxy to external/dand
│       └── core.py              # Dandelion pipeline runner (prep, sample, refine)
├── external/                    # Bundled TCCL Git submodules (triage, dand, KSPies)
├── Examples/                    # Standalone molecular & periodic solid-state examples
│   ├── 1_Cluster/               # Molecular scripts (1_PySCF.py, 2_ORCA.py, 3_QCHEM.py, 4_CP2K.py)
│   ├── 2_Solid/                 # Native periodic input decks (1_VASP/, 2_FHIAIMS/, 3_CP2K/)
│   ├── 3_Dispersion.py          # D2C-DFT and HF-DFT-D4 dispersion example
│   ├── 4_Triage.py              # Reaction sensitivity triage example
│   └── 5_Dandelion.py           # Automated reaction-space sampling pipeline example
├── Tutorial/                    # 3-part Jupyter notebooks (1_Theory, 2_Molecular_D2C, 3_Solid_State)
└── docs/                        # Documentation portal (docs/index.html & docs/serve.py)
```

---

## 2. Installation

Installing `YESCAPE` via `pip install -e .` automatically initializes all bundled laboratory submodules (`external/triage`, `external/dand`, and `external/KSPies`) via `setup.py`.

```bash
# 1. Clone the repository and install YESCAPE in editable mode
git clone --recurse-submodules https://github.com/tcclyonsei/YEScape.git
cd dcdft_tutorial

# 2. Create the conda environment and install YESCAPE
conda env create -f environment.yml
conda activate yescape
pip install -e .
```

Optional companion environments for running GFN2-xTB / XGBoost predictions in `Yescape.Triage` or transition-state sampling in `Yescape.Dandelion`:
```bash
conda env create -f external/triage/environment.yml
conda env create -f external/dand/environment.yml
```

---

## 3. Core Subpackages & Quickstart

### 3.1 `Yescape.PySCF` & `Yescape.PySCF.KSPies`
In PySCF, evaluating any density functional non-self-consistently on a converged density matrix `dm` is done natively via `dft.RKS(mol, xc=xc).energy_tot(dm)`. `Yescape.PySCF` provides specialized extensions for open-shell systems (`CUHF`), large-basis projections (`dual_basis_dm`), and Kohn–Sham inversion (`Yescape.PySCF.KSPies`, also aliased at `Yescape.KSPies`):

```python
from pyscf import dft, scf
from Yescape import Structure
from Yescape.PySCF import CUHF, dual_basis_dm
from Yescape.PySCF.KSPies import RWY, RZMP

# 1. Open-shell triplet O2 with Constrained-UHF (eliminates spin contamination)
o2 = Structure.from_xyz("Examples/structures/O2.xyz", spin=2)
mol_o2 = o2.to_pyscf(basis="6-31g", verbose=0)
mf_cuhf = CUHF(mol_o2).run()
e_hf_r2scan = dft.UKS(mol_o2, xc="r2scan").energy_tot(mf_cuhf.make_rdm1())

# 2. Dual-basis HF density projection (def2-SVPD -> def2-QZVPPD)
water = Structure.from_xyz("Examples/structures/H2O.xyz")
mol_small = water.to_pyscf(basis="def2-svpd", verbose=0)
mol_large = water.to_pyscf(basis="def2-qzvppd", verbose=0)
dm_small = scf.RHF(mol_small).run().make_rdm1()
dm_large = dual_basis_dm(mol_small, mol_large, dm_small)
e_dual = dft.RKS(mol_large, xc="r2scan").energy_tot(dm_large)

# 3. Kohn-Sham Inversion (Wu-Yang RWY & Zhao-Morrison-Parr RZMP)
mw = RWY(mol_small, dm_small)
mw.run()
```

### 3.2 `Yescape.Transpile`: External Code Transpilers (`Orca`, `QChem`, `Disp`)
```python
from Yescape import Structure
from Yescape.Transpile import Orca, QChem, Disp

water = Structure.from_xyz("Examples/structures/H2O.xyz")

# Generate ORCA and Q-Chem inputs + run.sh scripts (use mode='run' to execute locally)
Orca(water, basis="def2-SVPD", xc=["PBE", "r2SCAN"], workdir="orca_h2o", mode="write").execute()
QChem(water, basis="def2-tzvppd", xc="r2scan", jobtype="force", workdir="qchem_h2o", mode="write").execute()

# Evaluate D2C-r2SCAN dispersion energy in Hartree
e_disp = Disp(water, xc="r2scan", scheme="d2c").energy()
```

### 3.3 `Yescape.Triage`: Reaction Density-Sensitivity Triage & TreeSHAP Attribution
```python
from Yescape import Structure
from Yescape.Triage import Triage, classify_coverage, triage_band, launch_webui

f2 = Structure(["F", "F"], [[0, 0, 0], [0, 0, 1.4119]], name="F2")
f  = Structure(["F"], [[0, 0, 0]], spin=1, name="F")

print(classify_coverage(f2.symbols))   # ('calibrated', [])
print(triage_band(4.70))               # ('BE VERY CAUTIOUS', ...)

job = Triage([(f2, -1), (f, 2)], workdir="triage_f2", mode="write")
job.execute()
```

### 3.4 `Yescape.Dandelion` (`Yescape.Dand`): Automated Chemical Reaction Space Sampling
```python
from Yescape.Dandelion import Dand

job = Dand(
    stage="all",
    smiles=["C=CC=C.C=C", "C=CC=C.C=CC=O"],
    max_workers=4,
    orca_command="orca",
    workdir="dand_diels_alder",
    mode="write",
)
job.execute()
```

---

## 4. Documentation Website (`docs/`)

To launch the local documentation portal (`docs/index.html`):

```bash
python docs/serve.py --port 8080
# Open http://127.0.0.1:8080 in your browser
```
