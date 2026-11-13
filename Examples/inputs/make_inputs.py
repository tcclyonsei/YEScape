"""Write the ORCA, Q-Chem, FHI-aims, VASP, CP2K, and dftd4 input examples in this directory.

Molecular examples (H2O, O2) are written via YESCAPE transpilers and CP2K standalone writer.
Solid examples (diamond crystal, free C atom, and bulk water) are written using native
VASP, FHI-aims, and CP2K input generators as demonstrated in Examples/2_Solid/.

Rerun this script to regenerate them after changing a structure or a setting.

H2O/         closed shell (RHF reference; ORCA, Q-Chem, CP2K)
O2/          triplet (UHF and ROHF references)
diamond/     periodic HF-DFT with FHI-aims and VASP, and the free C atom for the cohesive energy
bulk_water/  periodic HF-r2SCAN with CP2K (forces & analytical stress tensor)
"""
import importlib.util
from pathlib import Path

from Yescape import Structure
from Yescape.Transpile import Disp, Orca, QChem

HERE = Path(__file__).resolve().parent
STRUC = HERE.parent / 'structures'
EXT_CP2K = HERE.parent.parent / 'External_examples' / 'CP2K_DC_DFT_example'
BASIS = 'def2-TZVPPD'                  # production basis of the recommended recipe
ORCA_XC = ['PBE', 'r2SCAN', 'B3LYP']
QCHEM_XC = ['pbe', 'r2scan', 'b3lyp']

# Import standalone cluster input generator
spec_cp2k_cluster = importlib.util.spec_from_file_location("cp2k_cluster_example", HERE.parent / '1_Cluster' / '4_CP2K.py')
cp2k_cluster_mod = importlib.util.module_from_spec(spec_cp2k_cluster)
spec_cp2k_cluster.loader.exec_module(cp2k_cluster_mod)

water = Structure.from_xyz(STRUC / 'H2O.xyz')
o2 = Structure.from_xyz(STRUC / 'O2.xyz', spin=2)
a = 3.567                              # diamond lattice constant (Angstrom)
diamond = Structure(['C', 'C'], [[0, 0, 0], [a / 4, a / 4, a / 4]],
                    lattice=[[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], name='diamond')
c_atom = Structure(['C'], [[0, 0, 0]], spin=2, name='C')
AIMS_XC = ['r2scan', 'pbe']
AIMS_SPECIES = '$AIMS_SPECIES_DIR'     # species_defaults/defaults_2020/tight on the machine that runs run.sh

jobs = [
    # H2O: HF-DFT energies with ORCA and Q-Chem, analytic HF-DFT forces with Q-Chem
    Orca(water, BASIS, xc=ORCA_XC, workdir=HERE / 'H2O' / 'orca-rhf',
         nprocs=4, maxcore=2000, keywords='TightSCF'),
    QChem(water, BASIS.lower(), xc=QCHEM_XC, workdir=HERE / 'H2O' / 'qchem-sp', nprocs=4),
    QChem(water, BASIS.lower(), xc='r2scan', jobtype='force', workdir=HERE / 'H2O' / 'qchem-force'),
    # D2C-r2SCAN dispersion through the dftd4 program (add it to the HF-r2SCAN energy)
    Disp(water, 'r2scan', 'd2c', workdir=HERE / 'H2O' / 'dftd4-d2c-r2scan'),
    # O2: spin-contaminated UHF versus ROHF densities
    Orca(o2, BASIS, xc=ORCA_XC, reference='U', workdir=HERE / 'O2' / 'orca-uhf',
         nprocs=4, maxcore=2000, keywords='TightSCF'),
    Orca(o2, BASIS, xc=ORCA_XC, reference='RO', workdir=HERE / 'O2' / 'orca-rohf',
         nprocs=4, maxcore=2000, keywords='TightSCF'),
    QChem(o2, BASIS.lower(), xc=QCHEM_XC, reference='U', workdir=HERE / 'O2' / 'qchem-uhf', nprocs=4),
    Disp(o2, 'r2scan', 'd2c', workdir=HERE / 'O2' / 'dftd4-d2c-r2scan'),
    # D2C dispersion for diamond crystal
    Disp(diamond, 'r2scan', 'd2c', workdir=HERE / 'diamond' / 'dftd4-d2c-r2scan'),
]

for job in jobs:
    print(job.execute().relative_to(HERE))

# CP2K H2O cluster DC-PBE calculation (forces included)
print(cp2k_cluster_mod.write_cp2k_cluster_input(
    workdir=HERE / 'H2O' / 'cp2k-pbe',
    structure=water,
    xc='pbe',
    project_name='H2O_DC_PBE',
    calc_forces=True,
).relative_to(HERE))

# Native solid examples copied from Examples/2_Solid/
import shutil

solid_dir = HERE.parent / '2_Solid'

# VASP
vasp_dest = HERE / 'diamond' / 'vasp-crystal'
vasp_dest.mkdir(parents=True, exist_ok=True)
for f in (solid_dir / '1_VASP').glob('*'):
    if f.is_file() and f.name != 'README.md':
        shutil.copy2(f, vasp_dest / f.name)
print((vasp_dest / 'run.sh').relative_to(HERE))

# FHI-aims
aims_dest = HERE / 'diamond' / 'fhiaims-crystal'
aims_dest.mkdir(parents=True, exist_ok=True)
for f in (solid_dir / '2_FHIAIMS').glob('*'):
    if f.is_file() and f.name != 'README.md':
        shutil.copy2(f, aims_dest / f.name)
print((aims_dest / 'run.sh').relative_to(HERE))

# CP2K bulk water
cp2k_dest = HERE / 'bulk_water' / 'cp2k-r2scan'
cp2k_dest.mkdir(parents=True, exist_ok=True)
for f in (solid_dir / '3_CP2K').glob('*'):
    if f.is_file() and f.name != 'README.md':
        shutil.copy2(f, cp2k_dest / (f.name if f.name != 'cp2k.inp' else 'input.inp'))
print((cp2k_dest / 'run.sh').relative_to(HERE))

