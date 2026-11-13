"""HF-DFT and electronic structure workflow transpiler for ORCA.

hf.inp      : HF SCF -> hf.gbw
<xc>.inp    : reads hf.gbw (MORead) and stops after one SCF iteration, so the
              functional is evaluated on the HF orbitals (%scf MaxIter 1 end)

Every functional reads hf.gbw directly. A $new_job chain would instead start
each job from the orbitals of the previous functional.
"""
from __future__ import annotations

import re

from ..base import BashTranspiler, HFDFTResult
from ..struc2input import Structure

REFERENCES = {'R': 'RHF', 'U': 'UHF', 'RO': 'ROHF'}


def _tag(xc):
    return re.sub(r'[^A-Za-z0-9]+', '_', xc).strip('_').lower()


def _last_float(text, pattern):
    hits = re.findall(pattern, text)
    return float(hits[-1]) if hits else None


class Orca(BashTranspiler):
    """HF-DFT input/run/parse transpiler for ORCA.

    xc        : ORCA functional keyword(s), e.g. 'PBE' or ['PBE', 'r2SCAN', 'B3LYP']
    reference : 'R', 'U', 'RO', or 'auto' (R for closed shell, U otherwise)
    keywords  : extra simple-input keywords added to every job (e.g. 'TightSCF DefGrid3')
    """
    default_command = 'orca'

    def __init__(self, structure: Structure, basis, xc='PBE', reference='auto', *,
                 workdir='orca', mode='write', command=None, nprocs=1, maxcore=None, keywords=''):
        super().__init__(workdir, mode, command)
        if structure.periodic:
            raise ValueError('Orca handles clusters only')
        if reference == 'auto':
            reference = 'R' if structure.spin == 0 else 'U'
        reference = reference.upper()
        if reference not in REFERENCES:
            raise ValueError(f'ORCA reference must be one of {tuple(REFERENCES)} or "auto", got {reference!r}')
        if reference == 'R' and structure.spin != 0:
            raise ValueError('RHF needs spin=0; use U or RO for open shells')
        self.structure = structure
        self.basis = basis
        self.xcs = [xc] if isinstance(xc, str) else list(xc)
        self.reference = reference
        self.nprocs = nprocs
        self.maxcore = maxcore
        self.keywords = keywords

    def _job(self, simple, blocks=''):
        st = self.structure
        lines = [f'! {simple} {self.basis} {self.keywords}'.rstrip()]
        if self.nprocs > 1:
            lines.append(f'%pal nprocs {self.nprocs} end')
        if self.maxcore:
            lines.append(f'%maxcore {self.maxcore}')
        if blocks:
            lines.append(blocks)
        lines += [f'* xyz {st.charge} {st.multiplicity}', *st.atom_lines(), '*', '']
        return '\n'.join(lines)

    def _write_files(self):
        self._write_text('hf.inp', self._job(REFERENCES[self.reference]))
        # ORCA needs its full path for parallel runs, and its directory in PATH / LD_LIBRARY_PATH
        cmds = [
            'ulimit -s unlimited 2>/dev/null || true',
            f'ORCA=$(command -v {self.command})',
            'export PATH="$(dirname "$ORCA"):$PATH"',
            'if [ -d "$(dirname "$ORCA")/../lib" ]; then',
            '  export LD_LIBRARY_PATH="$(dirname "$ORCA")/../lib:${LD_LIBRARY_PATH:-}"',
            'fi',
            'if [ -d "/home/bjbowling123/Module/openmpi/bin" ]; then',
            '  export PATH="/home/bjbowling123/Module/openmpi/bin:$PATH"',
            '  export LD_LIBRARY_PATH="/home/bjbowling123/Module/openmpi/lib:${LD_LIBRARY_PATH:-}"',
            'fi',
            '# Clean temporary files from previous runs to prevent file-lock or overwrite conflicts',
            'rm -f hf.tmp* hf.*.tmp* hf.bas* hf.densities* hf.propint* *.tmp*',
            '"$ORCA" hf.inp > hf.out 2>&1',
        ]
        for xc in self.xcs:
            t = _tag(xc)
            self._write_text(f'{t}.inp', self._job(f'{xc} MORead', '%moinp "hf.gbw"\n%scf MaxIter 1 end'))
            cmds.append(f'rm -f {t}.tmp* {t}.*.tmp* {t}.bas* {t}.densities* {t}.propint*')
            cmds.append(f'"$ORCA" {t}.inp > {t}.out 2>&1 || true  # stops at MaxIter 1 by design')
        return '\n'.join(cmds) + '\n'

    def parse_output(self):
        hf = (self.workdir / 'hf.out').read_text()
        e_dft = {}
        for xc in self.xcs:
            out = self.workdir / f'{_tag(xc)}.out'
            text = out.read_text()
            e = _last_float(text, r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)')
            if e is None:
                e = _last_float(text, r'Total Energy\s+:\s+(-?\d+\.\d+)\s+Eh')
            if e is None:
                raise RuntimeError(f'no FINAL SINGLE POINT ENERGY in {out}')
            e_dft[xc] = e

        e_hf = _last_float(hf, r'FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)')
        if e_hf is None:
            e_hf = _last_float(hf, r'Total Energy\s+:\s+(-?\d+\.\d+)\s+Eh')

        s2 = _last_float(hf, r'Expectation value of <S\*\*2>\s*:\s*(-?\d+\.\d+)')
        if s2 is None:
            s2 = _last_float(hf, r'<S\*\*2>\s+:\s+(\d+\.\d+)')

        converged = 'SCF CONVERGED AFTER' in hf or 'SUCCESS' in hf or 'VARIABLE STEP SCF CYCLE HAS CONVERGED' in hf
        return HFDFTResult(
            reference=self.reference,
            basis=self.basis,
            e_hf=e_hf,
            e_dft=e_dft,
            s2=s2,
            converged=converged,
        )


OrcaTranspiler = Orca
