"""HF-DFT with VASP, for periodic structures and surfaces.

A periodic calculation of DFT on the Hartree-Fock density follows two steps:
1. Converge periodic Hartree-Fock (HF) with exact exchange:
       LHFCALC  = .TRUE.
       LFOCKACE = .TRUE.
       AEXX     = 1.0
       ALDAC    = 0.0
       AGGAC    = 0.0
       LWAVE    = .TRUE.
   This writes the converged orbitals to WAVECAR.

2. Evaluate the chosen density functional (e.g. PBE, r2SCAN) on the HF density:
       ISTART   = 1
       ALGO     = Eigenval
       GGA      = PE    (or METAGGA = R2SCAN, etc.)
       LWAVE    = .FALSE.
   With ALGO = Eigenval, VASP evaluates the eigenvalues and total energy for
   the fixed orbitals read from WAVECAR without performing SCF iterations.

Energies from OUTCAR/OSZICAR (in eV) are converted to Hartree (HARTREE_EV).
"""
from __future__ import annotations

import os
import re
import shlex
import shutil
import warnings
from pathlib import Path

from ..base import BashTranspiler, HFDFTResult
from ..struc2input import Structure

HARTREE_EV = 27.2113845          # eV per Hartree (matching FHI-aims / pyDC convention)

# Supported VASP functional mappings in INCAR
VASP_XC_TAGS = {
    'pbe':    {'GGA': 'PE'},
    'pbesol': {'GGA': 'PS'},
    'revpbe': {'GGA': 'RE'},
    'rpbe':   {'GGA': 'RP'},
    'r2scan': {'METAGGA': 'R2SCAN', 'LASPH': '.TRUE.'},
    'scan':   {'METAGGA': 'SCAN', 'LASPH': '.TRUE.'},
    'tpss':   {'METAGGA': 'TPSS', 'LASPH': '.TRUE.'},
    'm06l':   {'METAGGA': 'M06L', 'LASPH': '.TRUE.'},
    'lda':    {'GGA': 'CA'},
}

# Regex patterns for VASP OUTCAR and OSZICAR energy extraction
_FLOAT_REGEX = r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?'
_OUTCAR_SIGMA0 = rf'energy\s+without\s+entropy\s*=\s*{_FLOAT_REGEX}\s+energy\(sigma->0\)\s*=\s*({_FLOAT_REGEX})'
_OUTCAR_TOTEN = rf'free\s+energy\s+TOTEN\s*=\s*({_FLOAT_REGEX})\s+eV'
_OSZICAR_E0 = rf'E0=\s*({_FLOAT_REGEX})'
_OSZICAR_F = rf'F=\s*({_FLOAT_REGEX})'
_CONVERGED_EDIFF = 'aborting loop because EDIFF is reached'
_FINISHED_TIMING = 'General timing and accounting informations for this job'


def _key(xc: str) -> str:
    """Normalize functional string, e.g. 'r2SCAN' -> 'r2scan', 'M06-L' -> 'm06l'."""
    return re.sub(r'[-_\s]', '', xc.lower())


def _last_float(text: str, pattern: str) -> float | None:
    hits = re.findall(pattern, text)
    return float(hits[-1]) if hits else None


def _format_incar_dict(d: dict) -> list[str]:
    return [f'{k} = {v}' for k, v in d.items()]


class VASPTranspiler(BashTranspiler):
    """HF-DFT input/run/parse for VASP.

    structure      : periodic Structure with lattice (atoms in a box for isolated species)
    xc             : functional name or list of functionals (e.g. 'r2scan', ['r2scan', 'pbe'])
    k_grid         : (n1, n2, n3) mesh tuple for KPOINTS
    gamma          : True for Gamma-centered k-point mesh (default), False for Monkhorst-Pack
    encut          : ENCUT plane-wave energy cutoff in eV (e.g. 600). If None, VASP uses ENMAX from POTCAR
    ediff          : EDIFF SCF energy convergence criterion in eV (default: 1e-6)
    nelm           : NELM maximum number of electronic SCF steps (default: 500)
    ismear         : ISMEAR smearing scheme (default: 0 for Gaussian)
    sigma          : SIGMA smearing width in eV (default: 0.05)
    sensitivity    : If True, also run self-consistent DFT to calculate density sensitivity S
    potcar_dir     : directory containing element POTCAR subdirectories (e.g. '$VASP_PP_PATH')
    potcar_path    : explicit path to a single combined POTCAR file
    potcar_mapping : optional dict mapping element symbol to POTCAR subdirectory name (e.g. {'C': 'C_GW'})
    incar_hf       : extra INCAR parameters for the HF calculation (dict or str)
    incar_dft      : extra INCAR parameters for post-HF DFT calculations (dict or str)
    incar_all      : extra INCAR parameters added to every calculation (dict or str)
    workdir        : working directory (default: 'vasp')
    mode           : 'write' or 'run'
    command        : VASP executable invocation (default: 'vasp_std')
    """
    default_command = 'vasp_std'

    def __init__(self, structure: Structure, xc='r2scan', k_grid=(1, 1, 1), *,
                 gamma=True, encut=None, ediff=1e-6, nelm=500, ismear=0, sigma=0.05,
                 sensitivity=False, potcar_dir='$VASP_PP_PATH', potcar_path=None,
                 potcar_mapping=None, incar_hf=None, incar_dft=None, incar_all=None,
                 workdir='vasp', mode='write', command=None):
        super().__init__(workdir, mode, command)

        if not structure.periodic:
            raise ValueError('VASPTranspiler requires a periodic structure with a lattice (put molecules in a box)')
        if k_grid is None or len(k_grid) != 3:
            raise ValueError('k_grid must be a 3-element tuple or list (n1, n2, n3)')

        self.structure = structure
        self.xcs = [xc] if isinstance(xc, str) else list(xc)
        for f in self.xcs:
            if _key(f) not in VASP_XC_TAGS:
                raise ValueError(
                    f'Unsupported VASP functional {f!r}; available: {", ".join(VASP_XC_TAGS.keys())}'
                )
        if len({_key(f) for f in self.xcs}) != len(self.xcs):
            raise ValueError(f'duplicate functionals in {self.xcs}')

        self.k_grid = tuple(int(k) for k in k_grid)
        self.gamma = bool(gamma)
        self.encut = encut
        self.ediff = ediff
        self.nelm = nelm
        self.ismear = ismear
        self.sigma = sigma
        self.sensitivity = bool(sensitivity)

        self.potcar_dir = str(potcar_dir).rstrip('/') if potcar_dir is not None else None
        self.potcar_path = Path(potcar_path) if potcar_path is not None else None
        self.potcar_mapping = potcar_mapping or {}

        self.incar_hf = self._normalize_incar(incar_hf)
        self.incar_dft_extra = self._normalize_incar(incar_dft)
        self.incar_all = self._normalize_incar(incar_all)

    @staticmethod
    def _normalize_incar(inp) -> str:
        if inp is None:
            return ''
        if isinstance(inp, dict):
            return '\n'.join(f'{k} = {v}' for k, v in inp.items())
        return str(inp).strip()

    @staticmethod
    def tag(xc: str) -> str:
        """Tag for post-HF DFT job: 'hf_r2scan'."""
        return f'hf_{_key(xc)}'

    @staticmethod
    def scf_tag(xc: str) -> str:
        """Tag for self-consistent DFT job: 'scf_r2scan'."""
        return f'scf_{_key(xc)}'

    def species_order(self) -> list[str]:
        """Ordered list of unique element symbols, matching Structure.to_poscar()."""
        return list(dict.fromkeys(self.structure.symbols))

    def kpoints(self) -> str:
        """KPOINTS file content."""
        mesh_type = 'Gamma' if self.gamma else 'Monkhorst-Pack'
        lines = [
            f'Automatic mesh generated by pyDC for {self.structure.name}',
            '0',
            mesh_type,
            f' {self.k_grid[0]} {self.k_grid[1]} {self.k_grid[2]}',
            ' 0 0 0',
        ]
        return '\n'.join(lines) + '\n'

    def _base_incar_lines(self, job_name: str) -> list[str]:
        st = self.structure
        lines = [
            f'SYSTEM = {job_name}',
            f'ISPIN = {2 if st.spin != 0 else 1}',
        ]
        if st.spin != 0:
            lines.append(f'NUPDOWN = {st.spin}')
        lines += [
            'NSW = 0',
            f'EDIFF = {self.ediff:g}',
            f'NELM = {self.nelm}',
        ]
        if self.encut is not None:
            lines.append(f'ENCUT = {self.encut}')
        if self.ismear is not None:
            lines.append(f'ISMEAR = {self.ismear}')
        if self.sigma is not None:
            lines.append(f'SIGMA = {self.sigma:g}')
        return lines

    def incar_hf_content(self) -> str:
        """INCAR content for Hartree-Fock calculation."""
        lines = self._base_incar_lines(f'{self.structure.name}_hf')
        lines += [
            'LWAVE = .TRUE.',
            'LCHARG = .FALSE.',
            '# Hartree-Fock exact exchange',
            'LHFCALC = .TRUE.',
            'LFOCKACE = .TRUE.',
            'AEXX = 1.0',
            'ALDAC = 0.0',
            'AGGAC = 0.0',
        ]
        if self.incar_all:
            lines.append(self.incar_all)
        if self.incar_hf:
            lines.append(self.incar_hf)
        return '\n'.join(lines) + '\n'

    def incar_dft_content(self, xc: str) -> str:
        """INCAR content for post-HF DFT calculation on the HF density."""
        k = _key(xc)
        lines = self._base_incar_lines(f'{self.structure.name}_{self.tag(xc)}')
        lines += [
            'LWAVE = .FALSE.',
            'LCHARG = .FALSE.',
            '# Read HF WAVECAR and evaluate DFA on the HF density without SCF iterations',
            'ISTART = 1',
            'ALGO = Eigenval',
        ]
        lines += _format_incar_dict(VASP_XC_TAGS[k])
        if self.incar_all:
            lines.append(self.incar_all)
        if self.incar_dft_extra:
            lines.append(self.incar_dft_extra)
        return '\n'.join(lines) + '\n'

    def incar_scf_content(self, xc: str) -> str:
        """INCAR content for self-consistent DFT calculation."""
        k = _key(xc)
        lines = self._base_incar_lines(f'{self.structure.name}_{self.scf_tag(xc)}')
        lines += [
            'LWAVE = .FALSE.',
            'LCHARG = .FALSE.',
        ]
        lines += _format_incar_dict(VASP_XC_TAGS[k])
        if self.incar_all:
            lines.append(self.incar_all)
        if self.incar_dft_extra:
            lines.append(self.incar_dft_extra)
        return '\n'.join(lines) + '\n'

    def _write_files(self) -> str:
        # Common structure and k-points files
        self._write_text('POSCAR', self.structure.to_poscar())
        self._write_text('KPOINTS', self.kpoints())

        # If explicit POTCAR file is provided, copy it to workdir
        if self.potcar_path is not None and self.potcar_path.is_file():
            shutil.copy2(self.potcar_path, self.workdir / 'POTCAR')

        # Write INCAR for HF
        self._write_text('INCAR.hf', self.incar_hf_content())

        # Write INCAR for each post-HF DFT functional
        for xc in self.xcs:
            self._write_text(f'INCAR.{self.tag(xc)}', self.incar_dft_content(xc))
            if self.sensitivity:
                self._write_text(f'INCAR.{self.scf_tag(xc)}', self.incar_scf_content(xc))

        # Build bash commands for run.sh
        species = self.species_order()
        potcar_dir_str = self.potcar_dir if (self.potcar_dir and self.potcar_dir.startswith('$')) else shlex.quote(self.potcar_dir or '')

        potcar_cats = ' '.join(
            f'"$POTCAR_DIR/{self.potcar_mapping.get(s, s)}/POTCAR"' for s in species
        )

        cmds = [
            f'VASP="${{VASP_COMMAND:-{self.command}}}"',
            f'POTCAR_DIR={potcar_dir_str}',
            '',
            '# Check or construct POTCAR',
            'if [ ! -f POTCAR ]; then',
            '  if [ -n "$POTCAR_DIR" ] && [ -d "$POTCAR_DIR" ]; then',
            f'    cat {potcar_cats} > POTCAR',
            '  else',
            '    echo "Error: POTCAR not found in workdir and POTCAR_DIR \'$POTCAR_DIR\' not accessible." >&2',
            '    exit 1',
            '  fi',
            'fi',
            '',
            '# 1. Run HF calculation',
            'echo "==> [pyDC/VASP] Running HF calculation"',
            'rm -rf hf && mkdir hf && cd hf',
            'ln -sf ../POSCAR ../KPOINTS ../POTCAR .',
            'cp ../INCAR.hf INCAR',
            '$VASP > vasp.out',
            'cp OUTCAR ../hf.out 2>/dev/null || true',
            'cd ..',
            '',
        ]

        # 2. Run post-HF DFT calculations
        for xc in self.xcs:
            t = self.tag(xc)
            cmds += [
                f'# 2. Run HF-DFT: {xc} on HF density',
                f'echo "==> [pyDC/VASP] Running {t}"',
                f'rm -rf {t} && mkdir {t} && cd {t}',
                'ln -sf ../POSCAR ../KPOINTS ../POTCAR .',
                'cp ../hf/WAVECAR .',
                f'cp ../INCAR.{t} INCAR',
                '$VASP > vasp.out',
                f'cp OUTCAR ../{t}.out 2>/dev/null || true',
                'cd ..',
                '',
            ]

        # 3. Optional self-consistent DFT calculations
        if self.sensitivity:
            for xc in self.xcs:
                st = self.scf_tag(xc)
                cmds += [
                    f'# 3. Run self-consistent DFT: {xc}',
                    f'echo "==> [pyDC/VASP] Running {st}"',
                    f'rm -rf {st} && mkdir {st} && cd {st}',
                    'ln -sf ../POSCAR ../KPOINTS ../POTCAR .',
                    f'cp ../INCAR.{st} INCAR',
                    '$VASP > vasp.out',
                    f'cp OUTCAR ../{st}.out 2>/dev/null || true',
                    'cd ..',
                    '',
                ]

        return '\n'.join(cmds) + '\n'

    def _extract_energy_ev(self, job_dir: Path) -> tuple[float | None, bool]:
        """Extract total energy (in eV) and convergence status from a job directory."""
        outcar = job_dir / 'OUTCAR'
        oszicar = job_dir / 'OSZICAR'

        text_outcar = outcar.read_text(errors='replace') if outcar.is_file() else ''
        text_oszicar = oszicar.read_text(errors='replace') if oszicar.is_file() else ''

        # 1. Check energy in OUTCAR: prefer energy(sigma->0), then TOTEN
        ev = _last_float(text_outcar, _OUTCAR_SIGMA0)
        if ev is None:
            ev = _last_float(text_outcar, _OUTCAR_TOTEN)

        # 2. If OUTCAR missing or didn't contain energy, check OSZICAR
        if ev is None and text_oszicar:
            ev = _last_float(text_oszicar, _OSZICAR_E0)
            if ev is None:
                ev = _last_float(text_oszicar, _OSZICAR_F)

        # 3. Check convergence status
        converged = False
        if text_outcar:
            if _CONVERGED_EDIFF in text_outcar or _FINISHED_TIMING in text_outcar:
                converged = True
        elif text_oszicar:
            converged = True

        return ev, converged

    def parse_output(self) -> HFDFTResult:
        """Parse HF and post-HF DFT energies (and optional SCF DFT energies) in Hartree."""
        # Parse HF
        hf_dir = self.workdir / 'hf'
        hf_ev, hf_conv = self._extract_energy_ev(hf_dir)
        if hf_ev is None:
            # Check fallback hf.out in workdir
            hf_out = self.workdir / 'hf.out'
            if hf_out.is_file():
                text = hf_out.read_text(errors='replace')
                hf_ev = _last_float(text, _OUTCAR_SIGMA0) or _last_float(text, _OUTCAR_TOTEN)
                hf_conv = (_CONVERGED_EDIFF in text) or (_FINISHED_TIMING in text)

        if hf_ev is None:
            raise RuntimeError(f'Could not extract HF energy from {hf_dir} or {self.workdir / "hf.out"}')

        e_hf = hf_ev / HARTREE_EV
        converged = hf_conv

        # Parse post-HF DFT energies
        e_dft = {}
        for xc in self.xcs:
            t = self.tag(xc)
            dft_dir = self.workdir / t
            dft_ev, dft_conv = self._extract_energy_ev(dft_dir)
            if dft_ev is None:
                dft_out = self.workdir / f'{t}.out'
                if dft_out.is_file():
                    text = dft_out.read_text(errors='replace')
                    dft_ev = _last_float(text, _OUTCAR_SIGMA0) or _last_float(text, _OUTCAR_TOTEN)
                    dft_conv = (_FINISHED_TIMING in text) or (_CONVERGED_EDIFF in text)

            if dft_ev is None:
                raise RuntimeError(f'Could not extract {xc} energy from {dft_dir} or {self.workdir / f"{t}.out"}')

            e_dft[xc] = dft_ev / HARTREE_EV
            converged = converged and dft_conv

        # Parse self-consistent DFT energies if sensitivity=True
        e_scf = {}
        if self.sensitivity:
            for xc in self.xcs:
                st = self.scf_tag(xc)
                scf_dir = self.workdir / st
                scf_ev, scf_conv = self._extract_energy_ev(scf_dir)
                if scf_ev is None:
                    scf_out = self.workdir / f'{st}.out'
                    if scf_out.is_file():
                        text = scf_out.read_text(errors='replace')
                        scf_ev = _last_float(text, _OUTCAR_SIGMA0) or _last_float(text, _OUTCAR_TOTEN)
                        scf_conv = (_FINISHED_TIMING in text) or (_CONVERGED_EDIFF in text)

                if scf_ev is not None:
                    e_scf[xc] = scf_ev / HARTREE_EV
                    converged = converged and scf_conv

        basis_desc = f'PAW (ENCUT={self.encut})' if self.encut else 'PAW'
        return HFDFTResult(
            reference='U' if self.structure.spin != 0 else 'R',
            basis=basis_desc,
            e_hf=e_hf,
            e_dft=e_dft,
            e_scf=e_scf,
            converged=converged,
        )
