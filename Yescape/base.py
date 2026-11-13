"""Core abstractions shared across YESCAPE modules: result containers and the bash execution runner."""
from __future__ import annotations

import subprocess
from dataclasses import dataclass, field
from pathlib import Path

MODES = ('write', 'run')


@dataclass
class HFDFTResult:
    reference: str                              # 'R', 'U', 'RO', or 'CU'
    basis: str                                  # 'primary' or 'primary/secondary' for dual basis
    e_hf: float = None                          # SCF HF energy (Hartree)
    e_dft: dict = field(default_factory=dict)   # xc -> E_xc[rho_HF] (Hartree)
    e_scf: dict = field(default_factory=dict)   # xc -> E_xc[rho_xc], self-consistent DFT (Hartree)
    s2: float = None                            # <S^2> of the HF reference
    converged: bool = True
    gradient: dict = field(default_factory=dict)  # xc -> (natm, 3) HF-DFT nuclear gradient (Hartree/Bohr)

    @property
    def forces(self):
        """Forces = -gradient (Hartree/Bohr)."""
        return {xc: -g for xc, g in self.gradient.items()}

    @property
    def sensitivity(self):
        """Density sensitivity S = |E[rho_DFA] - E[rho_HF]| (Hartree) for every xc with an SCF energy."""
        return {xc: abs(self.e_scf[xc] - self.e_dft[xc]) for xc in self.e_scf if xc in self.e_dft}

    def __str__(self):
        head = f'{self.reference}HF/{self.basis}'
        if self.e_hf is not None:
            head += f'  E_HF = {self.e_hf:.8f}'
        head += f'  converged={self.converged}'
        if self.s2 is not None:
            head += f'  <S^2> = {self.s2:.4f}'
        lines = [head]
        sens = self.sensitivity
        for xc, e in self.e_dft.items():
            line = f'  HF-{xc:<12s} {e:.8f}'
            if xc in sens:
                line += f'   SCF {self.e_scf[xc]:.8f}   S = {sens[xc]:.6f}'
            lines.append(line)
        return '\n'.join(lines)


class BashTranspiler:
    """Write inputs plus a bash script into workdir, then optionally run it and parse the output.

    mode='write' : execute() only writes the files. Run the script yourself
                   (e.g. on a cluster), then call parse_output().
    mode='run'   : execute() writes, runs `bash <script>` locally, and returns parse_output().
    command      : program to call in the script (default: default_command on PATH)
    """
    default_command = None
    script_name = 'run.sh'

    def __init__(self, workdir, mode='write', command=None):
        if mode not in MODES:
            raise ValueError(f'mode must be one of {MODES}, got {mode!r}')
        self.workdir = Path(workdir)
        self.mode = mode
        self.command = command or self.default_command

    def execute(self):
        return self.run() if self.mode == 'run' else self.write_input()

    def write_input(self):
        """Write all inputs and the bash script; return the script path."""
        self.workdir.mkdir(parents=True, exist_ok=True)
        body = self._write_files()
        script = self.workdir / self.script_name
        with open(script, 'w', newline='\n') as f:
            f.write('#!/bin/bash\nset -e\ncd "$(dirname "$0")"\n' + body)
        return script

    def run(self):
        script = self.write_input()
        code = subprocess.run(['bash', script.name], cwd=self.workdir).returncode
        if code != 0:
            raise RuntimeError(f'{script} exited with code {code}; check the outputs in {self.workdir}')
        return self.parse_output()

    def _write_text(self, name, text):
        with open(self.workdir / name, 'w', newline='\n') as f:
            f.write(text)

    def _write_files(self):
        """Write the program inputs into self.workdir and return the bash commands that run them."""
        raise NotImplementedError

    def parse_output(self):
        raise NotImplementedError
