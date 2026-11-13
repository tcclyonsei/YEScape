"""HF-DFT with Q-Chem (DC_DFT = TRUE).

mode='write' : only write qchem.inp and run.sh (copy to a cluster, run `bash run.sh`)
mode='run'   : also run run.sh here and parse qchem.out (needs `qchem` on PATH or command=...)
"""
from pathlib import Path

from Yescape import Structure
from Yescape.Transpile import QChem

STRUC = Path(__file__).resolve().parent.parent / 'structures'
MODE = 'write'

water = Structure.from_xyz(STRUC / 'H2O.xyz')
job = QChem(water, basis='def2-qzvppd', xc=['pbe', 'r2scan'],
            workdir='qchem_h2o', mode=MODE, nprocs=4)
print(job.execute())

# After running run.sh yourself (mode='write'), collect the energies with:
# print(job.parse_output())

# Analytic HF-DFT forces (Q-Chem solves the Z-vector response; this step runs in serial)
force = QChem(water, basis='def2-tzvppd', xc='r2scan', jobtype='force',
              workdir='qchem_h2o_force', mode=MODE, nprocs=4)
print(force.execute())
# res = force.parse_output(); res.forces['r2scan']  -> (natm, 3) array in Hartree/Bohr
