"""Structure container shared across YESCAPE modules.

Geometry comes from a file (xyz for clusters, any ASE-readable format for
solids) or directly from atomic symbols and coordinates; charge and spin are
set in code.
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

ELEMENTS = ('X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
            'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr '
            'Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra '
            'Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split()


@dataclass
class Structure:
    symbols: list
    coords: np.ndarray            # (natm, 3) in Angstrom
    charge: int = 0
    spin: int = 0                 # 2S = N_alpha - N_beta (PySCF convention)
    lattice: np.ndarray = None    # (3, 3) rows are lattice vectors in Angstrom; None for clusters
    name: str = 'mol'

    def __post_init__(self):
        self.symbols = list(self.symbols)
        self.coords = np.asarray(self.coords, dtype=float).reshape(-1, 3)
        if len(self.symbols) != len(self.coords):
            raise ValueError(f'{len(self.symbols)} symbols but {len(self.coords)} coordinates')
        if self.lattice is not None:
            self.lattice = np.asarray(self.lattice, dtype=float).reshape(3, 3)

    @property
    def natm(self):
        return len(self.symbols)

    @property
    def numbers(self):
        return np.array([ELEMENTS.index(s.capitalize()) for s in self.symbols])

    @property
    def multiplicity(self):
        return self.spin + 1

    @property
    def periodic(self):
        return self.lattice is not None

    @classmethod
    def from_xyz(cls, path, charge=0, spin=0, name=None):
        lines = Path(path).read_text().splitlines()
        natm = int(lines[0].split()[0])
        symbols, coords = [], []
        for line in lines[2:2 + natm]:
            s, x, y, z = line.split()[:4]
            symbols.append(s)
            coords.append([float(x), float(y), float(z)])
        return cls(symbols, coords, charge, spin, name=name or Path(path).stem)

    @classmethod
    def from_file(cls, path, charge=0, spin=0, name=None, **kwargs):
        """Read any format ASE understands (POSCAR, cif, geometry.in, extended xyz, ...)."""
        from ase.io import read
        return cls.from_ase(read(path, **kwargs), charge, spin, name or Path(path).stem)

    @classmethod
    def from_ase(cls, atoms, charge=0, spin=0, name='mol'):
        lattice = atoms.cell.array.copy() if atoms.pbc.any() else None
        return cls(atoms.get_chemical_symbols(), atoms.positions, charge, spin, lattice, name)

    def to_ase(self):
        """Convert this Structure into an ASE Atoms object."""
        from ase import Atoms
        if self.periodic:
            return Atoms(symbols=self.symbols, positions=self.coords, cell=self.lattice, pbc=True)
        return Atoms(symbols=self.symbols, positions=self.coords, pbc=False)

    def atom_lines(self, fmt='{:<3s} {:16.10f} {:16.10f} {:16.10f}'):
        return [fmt.format(s, *xyz) for s, xyz in zip(self.symbols, self.coords)]

    def to_xyz(self, comment=None):
        """xyz text; periodic structures get an extended-xyz Lattice= comment line."""
        if comment is None:
            comment = f'{self.name} charge={self.charge} spin={self.spin}'
            if self.periodic:
                cell = ' '.join(f'{v:.10f}' for v in self.lattice.ravel())
                comment = f'Lattice="{cell}" Properties=species:S:1:pos:R:3 pbc="T T T"'
        return '\n'.join([str(self.natm), comment, *self.atom_lines()]) + '\n'

    def to_geometry_in(self):
        """FHI-aims geometry.in with Cartesian coordinates; lattice_vector lines for periodic structures."""
        lines = [f'# {self.name}']
        if self.periodic:
            lines += ['lattice_vector {:20.12f} {:20.12f} {:20.12f}'.format(*v) for v in self.lattice]
        lines += ['atom {:20.12f} {:20.12f} {:20.12f} {}'.format(*xyz, s) for s, xyz in zip(self.symbols, self.coords)]
        return '\n'.join(lines) + '\n'

    def to_poscar(self, comment=None):
        """VASP 5 POSCAR with Cartesian coordinates; atoms are grouped by element."""
        if not self.periodic:
            raise ValueError('POSCAR needs a lattice')
        species = list(dict.fromkeys(self.symbols))
        order = [i for sp in species for i, s in enumerate(self.symbols) if s == sp]
        lines = [comment or self.name, '1.0']
        lines += ['  {:20.12f} {:20.12f} {:20.12f}'.format(*v) for v in self.lattice]
        lines += ['  ' + ' '.join(species), '  ' + ' '.join(str(self.symbols.count(sp)) for sp in species)]
        lines += ['Cartesian']
        lines += ['  {:20.12f} {:20.12f} {:20.12f}'.format(*self.coords[i]) for i in order]
        return '\n'.join(lines) + '\n'

    def to_pyscf(self, basis=None, **kwargs):
        """Build a PySCF Mole object from this Structure."""
        from pyscf import gto
        if self.periodic:
            raise ValueError('Use PySCF pbc.gto.Cell for periodic systems')
        atom = [[s, coord] for s, coord in zip(self.symbols, self.coords)]
        return gto.M(atom=atom, charge=self.charge, spin=self.spin, basis=basis, **kwargs)
