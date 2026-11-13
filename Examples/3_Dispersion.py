"""D2C-DFT and HF-DFT-D4.

D2C-DFT    = HF-DFT + D4 with D2C parameters
HF-DFT-D4  = HF-DFT + D4 with the original DFT-D4 parameters
"""
from pathlib import Path
import tempfile
from pyscf import dft, scf

from Yescape import Structure
from Yescape.Transpile import Disp

STRUC = Path(__file__).resolve().parent / 'structures'
XCS = ['pbe', 'r2scan', 'b3lyp']

mol = Structure.from_xyz(STRUC / 'x23_01_mol.xyz')
pyscf_mol = mol.to_pyscf(basis='def2-svp', verbose=0)
dm_hf = scf.RHF(pyscf_mol).run(verbose=0).make_rdm1()

print(f'{"":10s} {"HF-DFT":>14s} {"HF-DFT-D4":>14s} {"D2C-DFT":>14s}')
for xc in XCS:
    e = dft.RKS(pyscf_mol, xc=xc).energy_tot(dm_hf)
    d4 = Disp(mol, xc, 'd4').energy()
    d2c = Disp(mol, xc, 'd2c').energy()
    print(f'{xc:10s} {e:14.8f} {e + d4:14.8f} {e + d2c:14.8f}')

# The same D2C-r2SCAN D4 energy through the dftd4 program (input -> bash -> d4.out)
with tempfile.TemporaryDirectory() as tmp:
    print('dftd4 program:', Disp(mol, 'r2scan', workdir=tmp, mode='run').execute(), 'Eh')
