"""HF-DFT and gradient transpiler for Q-Chem's built-in DC-DFT (DC_DFT = TRUE).

Q-Chem converges HF, then evaluates the METHOD functional on the HF density
(Rana, Coons, Herbert, JPCL 13, 5275 (2022)). One job per functional,
chained with @@@ in a single input.
"""
from __future__ import annotations

import re

import numpy as np

from ..base import BashTranspiler, HFDFTResult
from ..struc2input import Structure

REFERENCES = ('R', 'U')
JOBTYPES = ('sp', 'force')


def parse_gradient(text, natm):
    """Last 'Gradient of ... Energy' block of a Q-Chem output as an (natm, 3) array (Hartree/Bohr).

    Q-Chem prints the gradient with x, y, z as rows and atoms as columns, in blocks of up to 6 atoms.
    """
    starts = [m.end() for m in re.finditer(r'Gradient of \w[^\n]*Energy[^\n]*\n', text)]
    if not starts:
        return None
    grad = np.zeros((3, natm))
    cols = []
    for line in text[starts[-1]:].splitlines():
        p = line.split()
        if not p:
            continue
        if not p[0].isdigit():                            # 'Max gradient component', dashes, ...
            break
        if all(t.isdigit() for t in p):                   # header row: atom indices
            cols = [int(t) - 1 for t in p]
        else:                                             # data row: component (1-3), then one value per atom
            grad[int(p[0]) - 1, cols] = [float(v) for v in p[1:1 + len(cols)]]
    return grad.T


class QChem(BashTranspiler):
    """HF-DFT input/run/parse transpiler for Q-Chem.

    xc        : Q-Chem METHOD name(s), e.g. 'pbe' or ['pbe', 'r2scan']
    reference : 'R', 'U', or 'auto' (R for closed shell, U otherwise)
    jobtype   : 'sp' or 'force'. 'force' gives analytic HF-DFT gradients
                (Z-vector response, serial in Q-Chem) in result.gradient / result.forces
    rem       : extra $rem entries applied to every job, e.g. {'xc_grid': 3}
    """
    default_command = 'qchem'

    def __init__(self, structure: Structure, basis, xc='pbe', reference='auto', *,
                 workdir='qchem', mode='write', command=None, nprocs=1, jobtype='sp', rem=None):
        super().__init__(workdir, mode, command)
        if structure.periodic:
            raise ValueError('QChem handles clusters only')
        if reference == 'auto':
            reference = 'R' if structure.spin == 0 else 'U'
        reference = reference.upper()
        if reference not in REFERENCES:
            raise ValueError(f'Q-Chem reference must be one of {REFERENCES} or "auto", got {reference!r}')
        if reference == 'R' and structure.spin != 0:
            raise ValueError('restricted HF needs spin=0; use U for open shells')
        if jobtype not in JOBTYPES:
            raise ValueError(f'jobtype must be one of {JOBTYPES}, got {jobtype!r}')
        self.structure = structure
        self.basis = basis
        self.xcs = [xc] if isinstance(xc, str) else list(xc)
        self.reference = reference
        self.nprocs = nprocs
        self.jobtype = jobtype
        self.rem = dict(rem or {})

    def _job(self, xc):
        st = self.structure
        rem = {'jobtype': self.jobtype, 'method': xc, 'dc_dft': 'true', 'basis': self.basis}
        if self.reference == 'U':
            rem['unrestricted'] = 'true'
        rem.update(self.rem)
        return '\n'.join(['$molecule', f'   {st.charge}  {st.multiplicity}', *('   ' + a for a in st.atom_lines()),
                          '$end', '', '$rem', *(f'   {k:<22s} {v}' for k, v in rem.items()), '$end', ''])

    def _write_files(self):
        self._write_text('qchem.inp', '\n@@@\n\n'.join(self._job(xc) for xc in self.xcs))
        return f'{self.command} -nt {self.nprocs} qchem.inp qchem.out\n'

    def parse_output(self):
        """Provisional: takes the last 'Total energy ... =' line of each job as its DC-DFT energy.

        Not yet checked against a real DC-DFT output; confirm with one before trusting it.
        """
        text = (self.workdir / 'qchem.out').read_text()
        jobs = re.split(r'Running Job \d+ of \d+', text)
        jobs = [j for j in jobs if 'Total energy' in j]
        if len(jobs) != len(self.xcs):
            raise RuntimeError(f'expected {len(self.xcs)} finished jobs in qchem.out, found {len(jobs)}')
        e_dft, s2, gradient = {}, None, {}
        for xc, job in zip(self.xcs, jobs):
            e_dft[xc] = float(re.findall(r'Total energy[^=\n]*=\s*(-?\d+\.\d+)', job)[-1])
            hits = re.findall(r'<S\^2>\s*=\s*(-?\d+\.\d+)', job)
            if s2 is None and hits:     # same HF reference in every job
                s2 = float(hits[-1])
            if self.jobtype == 'force':
                g = parse_gradient(job, self.structure.natm)
                if g is None:
                    raise RuntimeError(f'no gradient block for {xc} in qchem.out')
                gradient[xc] = g
        converged = 'Thank you very much for using Q-Chem' in text
        res = HFDFTResult(reference=self.reference, basis=self.basis, e_dft=e_dft, s2=s2, converged=converged)
        if gradient:
            res.gradient = gradient[self.xcs[0]] if len(self.xcs) == 1 else gradient
        return res


QChemTranspiler = QChem
