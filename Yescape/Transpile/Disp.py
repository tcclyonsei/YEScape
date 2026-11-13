"""D4 dispersion for DFT-D4, HF-DFT-D4, and D2C-DFT.

D2C-DFT = HF-DFT + D4 with parameters refit for HF densities
(Lee et al., JCTC 20, 7155 (2024), Table S1).
HF-DFT-D4 reuses the original DFT-D4 parameters of the self-consistent functional.

    E[D2C-PBE]    = E[HF-PBE] + Disp(st, 'pbe', 'd2c').energy()
    E[HF-PBE-D4]  = E[HF-PBE] + Disp(st, 'pbe', 'd4').energy()

Parameter tables were checked against d4.out files of Zenodo 10.5281/zenodo.20672303.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from ..base import BashTranspiler
from ..struc2input import Structure

BOHR = 0.52917721090380      # Angstrom, same constant as the dftd4 program

# (s8, a1, a2) with s6 = s9 = 1; Table S1 of Lee et al., JCTC 20, 7155 (2024)
D2C_PARAMS = {
    'pbe':     (1.78595387, 0.88511469, 2.32863362),
    'pbe0':    (1.53360351, 0.78689150, 3.25641582),
    'revpbe':  (1.80966761, 0.58558155, 2.71965468),
    'revpbe0': (1.74590783, 0.40385673, 4.26818294),
    'blyp':    (1.65244425, 0.56438878, 2.65715701),
    'b3lyp':   (1.35513689, 0.41757850, 3.84594813),
    'tpss':    (1.54044984, 0.69473318, 2.51512802),
    'tpss0':   (1.50843498, 0.60162555, 3.65500533),
    'scan':    (1.72616184, 0.06450398, 8.62911596),
    'scan0':   (3.69655894, 0.16214976, 8.90158495),
    'r2scan':  (0.02734375, 0.74707031, 3.34667969),
    'r2scan0': (3.97877459, 0.75987648, 5.45977445),
    'm06l':    (0.75781250, 0.81445313, 6.16992188),
    'm06':     (1.30522230, 0.83568617, 4.37780185),
}

# Original DFT-D4 parameters, same table
D4_PARAMS = {
    'pbe':     (0.95948085, 0.38574991, 4.80688534),
    'pbe0':    (1.20065498, 0.40085597, 5.02928789),
    'revpbe':  (1.74676530, 0.53634900, 3.07261485),
    'revpbe0': (1.57185414, 0.38705966, 4.11028876),
    'blyp':    (2.34076671, 0.44488865, 4.09330090),
    'b3lyp':   (2.02929367, 0.40868035, 4.53807137),
    'tpss':    (1.76596355, 0.42822303, 4.54257102),
    'tpss0':   (1.62438102, 0.40329022, 4.80537871),
    'scan':    (1.46126056, 0.62930855, 6.31284039),
    'scan0':   (6.1187, 0.3750, 8.1124),
    'r2scan':  (0.6019, 0.5156, 5.7734),
    'r2scan0': (0.8992, 0.4778, 5.8779),
    'm06l':    (0.59493760, 0.71422359, 6.35314182),
    'm06':     (0.16366729, 0.53456413, 6.06192174),
}

SCHEMES = {'d2c': D2C_PARAMS, 'd4': D4_PARAMS}


def damping_params(xc, scheme='d2c'):
    """Rational-damping parameters {s6, s8, s9, a1, a2} for a functional ('M06-L' -> 'm06l')."""
    table = SCHEMES[scheme.lower()]
    key = re.sub(r'[-_\s]', '', xc.lower())
    if key not in table:
        raise KeyError(f'no {scheme} parameters for {xc!r}; available: {", ".join(table)}')
    s8, a1, a2 = table[key]
    return dict(s6=1.0, s8=s8, s9=1.0, a1=a1, a2=a2)


def parse_d4_output(path):
    """Dispersion energy (Hartree) from a dftd4 output such as d4.out."""
    for line in Path(path).read_text().splitlines():
        if line.strip().startswith('Dispersion energy:'):
            return float(line.split()[2])
    raise RuntimeError(f'no "Dispersion energy" line in {path}')


class Disp(BashTranspiler):
    """D4 energy for a Structure, in-process (energy(), dftd4 Python API) or via the dftd4 program
    (write_input / run / execute, see BashTranspiler).

    xc     : functional name used to look up parameters
    scheme : 'd2c' (D2C-DFT) or 'd4' (original DFT-D4, also used for HF-DFT-D4)
    params : explicit {s6, s8, s9, a1, a2}; overrides xc/scheme
    """
    default_command = 'dftd4'
    script_name = 'run_d4.sh'

    def __init__(self, structure: Structure, xc=None, scheme='d2c', params=None,
                 workdir='d4', mode='write', command=None):
        super().__init__(workdir, mode, command)
        if params is None:
            if xc is None:
                raise ValueError('give either xc or params')
            params = damping_params(xc, scheme)
        self.structure = structure
        self.params = dict(params)

    def energy(self):
        """D4 dispersion energy in Hartree (via in-process Python API or CLI fallback)."""
        try:
            from dftd4.interface import DampingParam, DispersionModel
            st = self.structure
            kwargs = {}
            if st.periodic:
                kwargs = dict(lattice=st.lattice / BOHR, periodic=np.array([True, True, True]))
            model = DispersionModel(st.numbers, st.coords / BOHR, charge=float(st.charge), **kwargs)
            return float(model.get_dispersion(DampingParam(**self.params), grad=False)['energy'])
        except ImportError:
            import tempfile
            with tempfile.TemporaryDirectory() as tmp:
                fallback_job = Disp(self.structure, params=self.params, workdir=tmp,
                                    mode='run', command=self.command)
                return fallback_job.execute()

    # ---- dftd4 program: input -> bash -> output -------------------------------------
    def _write_files(self):
        st = self.structure
        geom = 'POSCAR' if st.periodic else 'coord.xyz'
        self._write_text(geom, st.to_poscar() if st.periodic else st.to_xyz())
        p = self.params
        return (f'{self.command} {geom} --charge {st.charge} --noedisp '
                f'--param {p["s6"]} {p["s8"]} {p["a1"]} {p["a2"]} --mbdscale {p["s9"]} > d4.out\n')

    def parse_output(self):
        """Dispersion energy (Hartree) from workdir/d4.out."""
        return parse_d4_output(self.workdir / 'd4.out')


DispTranspiler = Disp
Dispersion = Disp
