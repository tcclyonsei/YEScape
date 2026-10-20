"""Write the ORCA, Q-Chem, FHI-aims, and dftd4 input examples in this directory.

Every subdirectory holds the inputs plus a run script, as written by pyDC in mode='write'.
Rerun this script to regenerate them after changing a structure or a setting.

H2O/      closed shell (RHF reference)
O2/       triplet (UHF and ROHF references)
diamond/  periodic HF-DFT with FHI-aims, and the free C atom for the cohesive energy
"""
from pathlib import Path

from pyDC import Structure
from pyDC.Cluster.OrcaTranspiler import OrcaTranspiler
from pyDC.Cluster.QChemTranspiler import QChemTranspiler
from pyDC.DispTranspiler import DispTranspiler
from pyDC.PBC.FHIAIMSTranspiler import FHIAIMSTranspiler
from pyDC.PBC.VASPTranspiler import VASPTranspiler

HERE = Path(__file__).resolve().parent
STRUC = HERE.parent / 'structures'
BASIS = 'def2-TZVPPD'                  # production basis of the recommended recipe
ORCA_XC = ['PBE', 'r2SCAN', 'B3LYP']
QCHEM_XC = ['pbe', 'r2scan', 'b3lyp']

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
    OrcaTranspiler(water, BASIS, xc=ORCA_XC, workdir=HERE / 'H2O' / 'orca-rhf',
                   nprocs=4, maxcore=2000, keywords='TightSCF'),
    QChemTranspiler(water, BASIS.lower(), xc=QCHEM_XC, workdir=HERE / 'H2O' / 'qchem-sp', nprocs=4),
    QChemTranspiler(water, BASIS.lower(), xc='r2scan', jobtype='force', workdir=HERE / 'H2O' / 'qchem-force'),
    # D2C-r2SCAN dispersion through the dftd4 program (add it to the HF-r2SCAN energy)
    DispTranspiler(water, 'r2scan', 'd2c', workdir=HERE / 'H2O' / 'dftd4-d2c-r2scan'),
    # O2: spin-contaminated UHF versus ROHF densities
    OrcaTranspiler(o2, BASIS, xc=ORCA_XC, reference='U', workdir=HERE / 'O2' / 'orca-uhf',
                   nprocs=4, maxcore=2000, keywords='TightSCF'),
    OrcaTranspiler(o2, BASIS, xc=ORCA_XC, reference='RO', workdir=HERE / 'O2' / 'orca-rohf',
                   nprocs=4, maxcore=2000, keywords='TightSCF'),
    QChemTranspiler(o2, BASIS.lower(), xc=QCHEM_XC, reference='U', workdir=HERE / 'O2' / 'qchem-uhf', nprocs=4),
    DispTranspiler(o2, 'r2scan', 'd2c', workdir=HERE / 'O2' / 'dftd4-d2c-r2scan'),
    # diamond: periodic HF, then r2SCAN and PBE on the HF density; the free atom for E_coh
    FHIAIMSTranspiler(diamond, AIMS_XC, AIMS_SPECIES, k_grid=(8, 8, 8), occupation='gaussian 0.1',
                      workdir=HERE / 'diamond' / 'fhiaims-crystal'),
    FHIAIMSTranspiler(c_atom, AIMS_XC, AIMS_SPECIES, occupation='gaussian 1e-15',
                      workdir=HERE / 'diamond' / 'fhiaims-atom'),
    VASPTranspiler(diamond, ['r2scan', 'pbe'], k_grid=(8, 8, 8), encut=600,
                   potcar_dir='$VASP_PP_PATH', workdir=HERE / 'diamond' / 'vasp-crystal'),
    DispTranspiler(diamond, 'r2scan', 'd2c', workdir=HERE / 'diamond' / 'dftd4-d2c-r2scan'),
]

for job in jobs:
    print(job.execute().relative_to(HERE))
