"""Density-sensitivity triage with chemtriage (https://github.com/mhyeok1/triage).

chemtriage predicts the density sensitivity S = |Y[n_DFA] - Y[n_HF]| (kcal/mol, trained on
r2SCAN sensitivities of GMTKN55) of a reaction quantity Y from GFN2-xTB descriptors, before
any HF or DFT run. Quantities predicted at S >= 2 kcal/mol should get an explicit check
(PySCFTranspiler.run(..., sensitivity=True)).

chemtriage needs its own conda env with pinned builds ("dsxtb"), so pyDC writes the species
and calls its predict.py through bash rather than importing it.
"""
from __future__ import annotations

import os
import re
import shlex
from dataclasses import dataclass

from .base import BashTranspiler

FLAG = 2.0     # kcal/mol


@dataclass
class TriageResult:
    S: float                    # predicted density sensitivity (kcal/mol)
    tier: str                   # SAFE / LIKELY SAFE / BE CAUTIOUS / BE VERY CAUTIOUS
    applicability: str = None   # how close the reaction is to the GMTKN55 training data

    @property
    def flagged(self):
        """True when the quantity should be sent to an explicit sensitivity check."""
        return self.S >= FLAG


class TriageTranspiler(BashTranspiler):
    """chemtriage input/run/parse for one reaction.

    reaction   : list of (Structure, coeff) or (Structure, coeff, Z) with signed integer
                 stoichiometric coefficients, e.g. [(f2, -1), (f, 2)] for F2 -> 2 F.
                 Z = formula units per cell, for periodic species only.
    triage_dir : the chemtriage checkout that contains predict.py
    command    : Python of the chemtriage env, e.g. '~/miniforge3/envs/dsxtb/bin/python'
    """
    default_command = 'python'
    script_name = 'run_triage.sh'

    def __init__(self, reaction, triage_dir, *, workdir='triage', mode='write', command=None):
        super().__init__(workdir, mode, command)
        self.reaction = [tuple(r) for r in reaction]
        for st, coeff, *z in self.reaction:
            if int(coeff) != coeff or coeff == 0:
                raise ValueError(f'coefficient of {st.name} must be a nonzero integer, got {coeff}')
            if z and not st.periodic:
                raise ValueError(f'Z is only for periodic species ({st.name})')
        self.triage_dir = os.path.expanduser(str(triage_dir))

    def _write_files(self):
        tokens = []
        for i, (st, coeff, *z) in enumerate(self.reaction):
            name = f'{i + 1}_' + re.sub(r'[^A-Za-z0-9+-]+', '_', st.name) + '.xyz'
            self._write_text(name, st.to_xyz())
            tokens.append(f'{name}:{st.charge}:{st.spin}:{int(coeff):+d}' + (f':{z[0]}' if z else ''))
        predict = shlex.quote(f'{self.triage_dir.rstrip("/")}/predict.py')     # '~' was expanded in __init__
        return f'{self.command} {predict} {" ".join(tokens)} > triage.out\n'

    def parse_output(self):
        text = (self.workdir / 'triage.out').read_text(encoding='utf-8')
        s = re.search(r'predicted density sensitivity\s+S\s*=\s*(-?\d+\.\d+)', text)
        if s is None:
            err = re.search(r'ERROR:.*', text)
            raise RuntimeError(err.group(0) if err else f'no prediction in {self.workdir / "triage.out"}')
        tier = re.search(r'->\s*\[([A-Z ]+)\]', text)
        appl = re.search(r'applicability:\s*(.+)', text)
        return TriageResult(float(s.group(1)), tier.group(1) if tier else None,
                            appl.group(1).strip() if appl else None)
