"""Predict density sensitivity before any HF or DFT run (chemtriage, Section 3.4 of the tutorial).

Needs a chemtriage checkout (https://github.com/mhyeok1/triage) and its own env:
    conda env create -f <triage>/environment.yml     # env "dsxtb"
Set TRIAGE_DIR and TRIAGE_PYTHON below to match your installation.
"""
from pathlib import Path

from pyDC import Structure
from pyDC.TriageTranspiler import TriageTranspiler

TRIAGE_DIR = Path('~/triage').expanduser()
TRIAGE_PYTHON = Path('~/miniforge3/envs/dsxtb/bin/python').expanduser()
MODE = 'run'            # 'write' only writes the xyz files and run_triage.sh

# F2 -> 2 F: species, signed integer stoichiometric coefficient
f2 = Structure(['F', 'F'], [[0, 0, 0], [0, 0, 1.4119]], name='F2')
f = Structure(['F'], [[0, 0, 0]], spin=1, name='F')

job = TriageTranspiler([(f2, -1), (f, 2)], TRIAGE_DIR, workdir='triage_f2', mode=MODE, command=str(TRIAGE_PYTHON))
res = job.execute()
print(res)
if MODE == 'run' and res.flagged:
    print('S >= 2 kcal/mol: compute the density sensitivity explicitly, e.g.')
    print("  PySCFTranspiler(st, 'def2-tzvppd').run('r2scan', sensitivity=True)")
