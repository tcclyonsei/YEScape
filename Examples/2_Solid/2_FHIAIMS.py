"""Periodic HF-DFT with FHI-aims: cohesive energy of diamond.

One FHI-aims run per functional gives E_HF and E_DFA[n_HF] (xc hf + total_energy_method).
The free atom is computed the same way, without k-points. D2C adds the D4 term with the
molecular D2C parameters (Section 4.1 of the tutorial).

mode='write' : only write geometry.in, control.*.in and run.sh (copy to a cluster, run `bash run.sh`)
mode='run'   : also run run.sh here and parse the outputs (needs FHI-aims, see command=)
Set SPECIES to the species_defaults directory on the machine that runs the script.
"""
from pyDC import Structure
from pyDC.DispTranspiler import DispTranspiler
from pyDC.PBC.FHIAIMSTranspiler import HARTREE_EV, FHIAIMSTranspiler

MODE = 'write'
SPECIES = '$AIMS_SPECIES_DIR'          # e.g. .../species_defaults/defaults_2020/tight (covalent solids)
XCS = ['r2scan', 'pbe']                # the first converges HF, the others reuse its restart

a = 3.567                              # Angstrom
diamond = Structure(['C', 'C'], [[0, 0, 0], [a / 4, a / 4, a / 4]],
                    lattice=[[0, a / 2, a / 2], [a / 2, 0, a / 2], [a / 2, a / 2, 0]], name='diamond')
atom = Structure(['C'], [[0, 0, 0]], spin=2, name='C')       # triplet free atom

crystal = FHIAIMSTranspiler(diamond, XCS, SPECIES, k_grid=(8, 8, 8), occupation='gaussian 0.1',
                            workdir='aims_diamond', mode=MODE)
free = FHIAIMSTranspiler(atom, XCS, SPECIES, occupation='gaussian 1e-15', workdir='aims_C', mode=MODE)
print(crystal.execute())
print(free.execute())

# After running both run.sh (mode='write'), or directly with mode='run':
# rc, ra = crystal.parse_output(), free.parse_output()
# for xc in XCS:
#     e_cry = (rc.e_dft[xc] + DispTranspiler(diamond, xc, 'd2c').energy()) / diamond.natm
#     e_coh = ra.e_dft[xc] - e_cry          # a free atom has no D4 term; positive = bound
#     print(f'D2C-{xc}: E_coh = {e_coh * HARTREE_EV:.3f} eV/atom')
