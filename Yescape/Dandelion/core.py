"""Yescape.Dandelion: Automated chemical reaction space sampling for MLIP training.

Integrates the `external/dand` submodule (https://github.com/mhyeok1/dand).

Reference:
    M. Lee et al.,
    "Automated and Efficient Sampling of Chemical Reaction Space for Machine Learning
    Interatomic Potential Training",
    Adv. Sci. 12, 2409009 (2025).
    https://doi.org/10.1002/advs.202409009

Provides:
1. `Dandelion` (`Dand`): Workflow runner (`BashTranspiler` subclass) for the three Dandelion
   stages (`stage='prep'`, `'sample'`, `'refine'`, or `'all'`) supporting `mode='write'` and `mode='run'`.
2. Direct module access to `external/dand/dandelion` (`dandelion_prep`, `dandelion_sample`,
   `dandelion_refine`, `prep`, `segsm`, `neb`, `refine`, `utils`, `load_dandelion_module`).
"""
from __future__ import annotations

import importlib
import os
from pathlib import Path
import shlex
import shutil
import sys

from ..base import BashTranspiler

STAGES = ('prep', 'sample', 'refine', 'all')


def _find_dand_dir(dand_dir: str | Path | None = None) -> Path:
    """Resolve the Dandelion repository directory (`external/dand`)."""
    if dand_dir:
        return Path(dand_dir).expanduser()
    if 'DAND_DIR' in os.environ:
        return Path(os.environ['DAND_DIR']).expanduser()
    return Path(__file__).resolve().parent.parent.parent / 'external' / 'dand'


def _find_dand_command(command: str | None = None) -> str:
    """Resolve Python launcher for Dandelion (prefers `dand` conda environment if available)."""
    if command:
        return command
    if 'DAND_PYTHON' in os.environ:
        return os.environ['DAND_PYTHON']
    if shutil.which('dand'):
        return 'dand'
    return 'python'


def load_dandelion_module(submodule: str | None = None, dand_dir: str | Path | None = None):
    """Import `dandelion` (or `dandelion.<submodule>`) directly from `external/dand`."""
    ddir = _find_dand_dir(dand_dir).resolve()
    if not (ddir / 'dandelion').exists():
        raise FileNotFoundError(f"dandelion package not found in {ddir}")
    ddir_str = str(ddir)
    if ddir_str not in sys.path:
        sys.path.insert(0, ddir_str)
    target = f"dandelion.{submodule}" if submodule else "dandelion"
    return importlib.import_module(target)


class Dandelion(BashTranspiler):
    """Dandelion reaction-space sampling workflow runner (`prep`, `sample`, `refine`, or `all`).

    Parameters
    ----------
    stage : {'prep', 'sample', 'refine', 'all'}, default 'sample'
        Pipeline phase to generate/execute:
        - `'prep'`   : Generate isomer/conformer geometries from SMILES (`smiles.txt` -> `0_reactants/`)
        - `'sample'` : Run SE-GSM and NEB transition-state sampling (`0_reactants/` -> `xtb.h5`)
        - `'refine'` : Refine sampled structures with ORCA forces (`xtb.h5` -> `wb97x.h5`)
        - `'all'`    : Chain all three stages sequentially in `run_dand.sh`
    smiles : list[str] or str, optional
        SMILES strings to write into `workdir/smiles.txt` for the `'prep'` or `'all'` stages.
    input_path : str or Path, optional
        Existing input file or reactant directory for `'sample'` or `'refine'`.
    max_workers : int, default 4
        Number of parallel worker processes (`-n`).
    orca_command : str, optional
        Path to the ORCA executable (required for `'refine'` or `'all'`).
    dand_dir : str or Path, optional
        Path to the `external/dand` repository.
    """
    default_command = 'python'
    script_name = 'run_dand.sh'

    def __init__(
        self,
        stage: str = 'sample',
        *,
        smiles: list[str] | str | None = None,
        input_path: str | Path | None = None,
        max_workers: int = 4,
        orca_command: str = 'orca',
        dand_dir: str | Path | None = None,
        workdir: str | Path = 'dand_job',
        mode: str = 'write',
        command: str | None = None,
    ):
        if stage not in STAGES:
            raise ValueError(f"stage must be one of {STAGES}, got {stage!r}")
        if command is None:
            command = _find_dand_command(None)
        super().__init__(workdir, mode, command)
        self.stage = stage
        self.smiles = [smiles] if isinstance(smiles, str) else (list(smiles) if smiles else None)
        self.input_path = Path(input_path) if input_path else None
        self.max_workers = int(max_workers)
        self.orca_command = orca_command
        self.dand_dir = _find_dand_dir(dand_dir).resolve()

    def _cli_prefix(self) -> str:
        cli_py = shlex.quote(str(self.dand_dir / 'dandelion' / 'cli.py'))
        if self.command == 'dand' or self.command.endswith('/dand'):
            return self.command
        return f'PYTHONPATH={shlex.quote(str(self.dand_dir))}:${{PYTHONPATH:-}} {self.command} {cli_py}'

    def _write_files(self) -> str:
        if self.smiles:
            self._write_text('smiles.txt', '\n'.join(self.smiles) + '\n')

        prefix = self._cli_prefix()
        cmds = []

        if self.stage in ('prep', 'all'):
            inp = shlex.quote(str(self.input_path)) if self.input_path else 'smiles.txt'
            cmds.append(f'{prefix} prep -i {inp} -n {self.max_workers} > dand_prep.out 2>&1')

        if self.stage in ('sample', 'all'):
            inp = shlex.quote(str(self.input_path)) if (self.input_path and self.stage == 'sample') else '0_reactants'
            cmds.append(f'{prefix} sample -i {inp} -n {self.max_workers} > dand_sample.out 2>&1')

        if self.stage in ('refine', 'all'):
            inp = shlex.quote(str(self.input_path)) if (self.input_path and self.stage == 'refine') else '.'
            orca_bin = shlex.quote(self.orca_command)
            cmds.append(f'{prefix} refine -i {inp} -n {self.max_workers} --orca {orca_bin} > dand_refine.out 2>&1')

        return '\n'.join(cmds) + '\n'

    def parse_output(self) -> dict[str, object]:
        out = {'workdir': self.workdir, 'stage': self.stage, 'logs': {}, 'artifacts': []}
        for name in ('dand_prep.out', 'dand_sample.out', 'dand_refine.out'):
            p = self.workdir / name
            if p.exists():
                out['logs'][name] = p.read_text(encoding='utf-8', errors='replace')
        for h5 in ('xtb.h5', 'wb97x.h5', 'wb97x.db'):
            if (self.workdir / h5).exists():
                out['artifacts'].append(self.workdir / h5)
        return out


Dandelion.Dandelion = Dandelion
Dandelion.Dand = Dandelion
Dandelion.STAGES = STAGES
Dandelion.load_dandelion_module = staticmethod(load_dandelion_module)
Dand = Dandelion
