"""Automated chemical reaction space sampling using Yescape.Dandelion (Yescape.Dand).

Dandelion (Lee et al., Adv. Sci. 12, 2409009 (2025)) samples both equilibrium and
near-transition-state reactive regions of potential energy surfaces for MLIP training:
  1. stage='prep'   : Generate and optimize isomer/conformer geometries from SMILES
  2. stage='sample' : Explore reaction paths via xTB SE-GSM and NEB -> xtb.h5
  3. stage='refine' : Refine energies and forces with ORCA -> wb97x.h5
"""
from Yescape.Dandelion import Dand

MODE = 'write'           # 'write' writes smiles.txt and run_dand.sh; 'run' executes the pipeline

# Example Diels-Alder reactant SMILES
smiles_list = [
    'C=CC=C.C=C',
    'C=CC=C.C=CC=O',
]

job = Dand(
    stage='all',
    smiles=smiles_list,
    max_workers=4,
    orca_command='orca',
    workdir='dand_diels_alder',
    mode=MODE,
)
script_path = job.execute()
print(f"Generated Dandelion pipeline script: {script_path}")
