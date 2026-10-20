"""Periodic HF-DFT with VASP: cohesive energy of diamond.

One VASP calculation converges HF and writes WAVECAR (LHFCALC = .TRUE., LFOCKACE = .TRUE.).
The second calculation reads WAVECAR and evaluates the chosen functional (e.g. r2SCAN, PBE)
without further SCF cycles (ISTART = 1, ALGO = Eigenval), as in Section 4 of the tutorial.
The free atom is computed in a periodic box with k_grid=(1, 1, 1). D2C adds the D4 dispersion term
with molecular parameters (Section 4.1).

mode='write' : write POSCAR, KPOINTS, INCAR.* and run.sh (copy to a cluster, run `bash run.sh`)
mode='run'   : also run run.sh locally and parse the outputs (needs VASP)
Set POTCAR_DIR to the pseudopotential directory containing element folders (e.g. C/POTCAR).
"""
from pyDC import Structure
from pyDC.DispTranspiler import DispTranspiler
from pyDC.PBC.VASPTranspiler import HARTREE_EV, VASPTranspiler

MODE = 'write'
POTCAR_DIR = '$VASP_PP_PATH'            # or explicit path e.g. /opt/vasp/potpaw_PBE
XCS = ['r2scan', 'pbe']

a = 3.567                               # diamond lattice constant (Angstrom)
diamond = Structure(['C', 'C'], [[0, 0, 0], [a / 4, a / 4, a / 4]],
                    lattice=[[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], name='diamond')

# For an isolated atom in plane-wave codes, use a large periodic box (e.g. 15 A) and Gamma-only k-point
box_size = 15.0
atom = Structure(['C'], [[box_size / 2, box_size / 2, box_size / 2]],
                 lattice=[[box_size, 0, 0], [0, box_size, 0], [0, 0, box_size]],
                 spin=2, name='C')      # triplet free atom

crystal = VASPTranspiler(diamond, XCS, k_grid=(8, 8, 8), encut=600, potcar_dir=POTCAR_DIR,
                         workdir='vasp_diamond', mode=MODE)
free = VASPTranspiler(atom, XCS, k_grid=(1, 1, 1), encut=600, potcar_dir=POTCAR_DIR,
                      workdir='vasp_C', mode=MODE)

print(crystal.execute())
print(free.execute())

# After running both run.sh (mode='write'), or directly with mode='run':
# rc, ra = crystal.parse_output(), free.parse_output()
# for xc in XCS:
#     e_cry = (rc.e_dft[xc] + DispTranspiler(diamond, xc, 'd2c').energy()) / diamond.natm
#     e_coh = ra.e_dft[xc] - e_cry          # a free atom has no D4 term; positive = bound
#     print(f'D2C-{xc}: E_coh = {e_coh * HARTREE_EV:.3f} eV/atom')

