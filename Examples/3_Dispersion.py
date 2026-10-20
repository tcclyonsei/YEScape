"""D2C-DFT and HF-DFT-D4.

D2C-DFT    = HF-DFT + D4 with D2C parameters
HF-DFT-D4  = HF-DFT + D4 with the original DFT-D4 parameters
"""
import tempfile
from pathlib import Path

from pyDC import Structure
from pyDC.Cluster.PySCFTranspiler import PySCFTranspiler
from pyDC.DispTranspiler import DispTranspiler

STRUC = Path(__file__).resolve().parent / 'structures'
XCS = ['pbe', 'r2scan', 'b3lyp']

mol = Structure.from_xyz(STRUC / 'x23_01_mol.xyz')
hfdft = PySCFTranspiler(mol, basis='def2-svp').run(XCS)

print(f'{"":10s} {"HF-DFT":>14s} {"HF-DFT-D4":>14s} {"D2C-DFT":>14s}')
for xc in XCS:
    e = hfdft.e_dft[xc]
    d4 = DispTranspiler(mol, xc, 'd4').energy()
    d2c = DispTranspiler(mol, xc, 'd2c').energy()
    print(f'{xc:10s} {e:14.8f} {e + d4:14.8f} {e + d2c:14.8f}')

# The same D2C-r2SCAN D4 energy through the dftd4 program (input -> bash -> d4.out)
with tempfile.TemporaryDirectory() as tmp:
    print('dftd4 program:', DispTranspiler(mol, 'r2scan', workdir=tmp, mode='run').execute(), 'Eh')
