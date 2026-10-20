"""HF-DFT with ORCA.

mode='write' : only write hf.inp, <xc>.inp, run.sh (copy to a cluster, run `bash run.sh`)
mode='run'   : also run run.sh here and parse the outputs (needs `orca` on PATH or command=...)
"""
from pathlib import Path

from pyDC import Structure
from pyDC.Cluster.OrcaTranspiler import OrcaTranspiler

STRUC = Path(__file__).resolve().parent.parent / 'structures'
MODE = 'write'

water = Structure.from_xyz(STRUC / 'H2O.xyz')
job = OrcaTranspiler(water, basis='def2-SVPD', xc=['PBE', 'r2SCAN', 'B3LYP'],
                     workdir='orca_h2o', mode=MODE, nprocs=4, maxcore=2000)
print(job.execute())

# After running run.sh yourself (mode='write'), collect the energies with:
# print(job.parse_output())
