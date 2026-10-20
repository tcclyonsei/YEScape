"""HF-DFT with FHI-aims, for periodic and non-periodic structures.

FHI-aims evaluates a second functional on the converged density of the SCF functional
(total_energy_method). With `xc hf`, one run gives both E_HF and E_DFA[n_HF]:

    xc                    hf
    total_energy_method   libxc MGGA_X_R2SCAN+MGGA_C_R2SCAN

The control settings follow the outputs of Kim, Song, Sogal, Burke and Sim, PRL 137, 066401 (2026),
Zenodo 10.5281/zenodo.20672303 (FHI-aims 230214). For several functionals the first job converges
HF and writes the ELSI restart. The other jobs read it and stop after zero SCF cycles
(sc_iter_limit 0), as in the X23, ICE7 and CO/NaCl data of that record. Such a job prints the
post-processed energy and then ends with '*** scf_solver: SCF cycle not converged.' instead of
'Have a nice day.', so run.sh does not stop on its exit code.

E_DFA[n_HF] is the 'Total energy post-processed' line. In the Zenodo outputs it equals the
'| GGA total energy' / '| Meta-GGA total energy' line that the reproduction scripts read.
"""
from __future__ import annotations

import re
import shlex
import warnings

from ..base import BashTranspiler, HFDFTResult
from ..struc2input import ELEMENTS, Structure

HARTREE_EV = 27.2113845          # FHI-aims' own conversion factor (eV per Hartree)

# xc -> total_energy_method, for the functionals used in the Zenodo data.
# LDA is left out: with total_energy_method pz-lda, FHI-aims prints no post-processed total.
TOTAL_ENERGY_METHOD = {
    'pbe':    'pbe',
    'revpbe': 'revpbe',
    'r2scan': 'libxc MGGA_X_R2SCAN+MGGA_C_R2SCAN',
    'm06l':   'libxc MGGA_X_M06_L+MGGA_C_M06_L',
}

RUN_DIR = 'aims_run'             # the jobs run here, so the ELSI restart always starts fresh

_POST = r'\|\s*Total energy post-processed\s*:\s*(-?\d+\.\d+E[-+]\d+)'
_SCF = r'\|\s*Total energy of the DFT / Hartree-Fock s\.c\.f\. calculation\s*:\s*(-?\d+\.\d+)'
_UNCORRECTED = r'\|\s*Total energy uncorrected\s*:\s*(-?\d+\.\d+E[-+]\d+)'
_CONVERGED = 'Self-consistency cycle converged.'
_FINISHED = 'Have a nice day'
_STOPPED_AT_LIMIT = 'scf_solver: SCF cycle not converged'     # expected end of an sc_iter_limit 0 job


def _key(xc):
    return re.sub(r'[-_\s]', '', xc.lower())


def _last_ev(text, pattern):
    hits = re.findall(pattern, text)
    return float(hits[-1]) if hits else None


class FHIAIMSTranspiler(BashTranspiler):
    """HF-DFT input/run/parse for FHI-aims.

    xc          : 'pbe', 'revpbe', 'r2scan', 'm06l', or a list of them
    species_dir : species_defaults directory *on the machine that runs the script*, e.g.
                  .../species_defaults/defaults_2020/tight or .../NAO-VCC-nZ/NAO-VCC-3Z.
                  run.sh appends <species_dir>/<ZZ>_<El>_default to every control.in.
    k_grid      : (n1, n2, n3), required for periodic structures
    occupation  : occupation_type, e.g. 'gaussian 0.01' (Zenodo: 0.1 covalent solids and graphite,
                  0.01 molecular crystals and CO/NaCl, 1e-15 free atoms). None keeps the FHI-aims default.
    reuse_hf    : True  -> later functionals read the HF restart with sc_iter_limit 0 (one HF SCF in total)
                  False -> every functional reconverges HF from the restart (a check, costs extra cycles)
    control     : extra control.in lines, dict {keyword: value} or str, added to every job
    command     : FHI-aims call, e.g. 'mpirun -np 64 aims.230214.scalapack.mpi.x'
    """
    default_command = 'aims.x'

    def __init__(self, structure: Structure, xc='r2scan', species_dir='$AIMS_SPECIES_DIR', k_grid=None, *,
                 occupation=None, reuse_hf=True, sc_iter_limit=300, sc_accuracy_etot=1e-6, control=None,
                 workdir='aims', mode='write', command=None):
        super().__init__(workdir, mode, command)
        self.xcs = [xc] if isinstance(xc, str) else list(xc)
        for f in self.xcs:
            if _key(f) not in TOTAL_ENERGY_METHOD:
                raise ValueError(f'no FHI-aims total_energy_method for {f!r}; available: {", ".join(TOTAL_ENERGY_METHOD)}')
        if len({_key(f) for f in self.xcs}) != len(self.xcs):
            raise ValueError(f'duplicate functionals in {self.xcs}')
        if structure.periodic:
            if k_grid is None or len(k_grid) != 3:
                raise ValueError('periodic structures need k_grid=(n1, n2, n3)')
        elif k_grid is not None:
            raise ValueError('k_grid is only for periodic structures')
        self.structure = structure
        self.species_dir = str(species_dir).rstrip('/')
        self.k_grid = None if k_grid is None else [int(k) for k in k_grid]
        self.occupation = occupation
        self.reuse_hf = reuse_hf
        self.sc_iter_limit = sc_iter_limit
        self.sc_accuracy_etot = sc_accuracy_etot
        if isinstance(control, dict):
            control = '\n'.join(f'{k} {v}' for k, v in control.items())
        self.control = control or ''

    @staticmethod
    def tag(xc):
        """Job name, as the method directories of the Zenodo data: 'hf_r2scan'."""
        return f'hf_{_key(xc)}'

    def control_in(self, xc, first=True):
        """control.in without the species blocks (run.sh appends those)."""
        st = self.structure
        tem = TOTAL_ENERGY_METHOD[_key(xc)]
        lines = [f'charge {float(st.charge)}', 'spin ' + ('collinear' if st.spin else 'none')]
        if tem.startswith('libxc'):
            lines.append('override_warning_libxc')
        lines += ['xc hf', f'total_energy_method {tem}']
        if self.k_grid:
            lines.append('k_grid {} {} {}'.format(*self.k_grid))
        lines += [f'sc_iter_limit {0 if self.reuse_hf and not first else self.sc_iter_limit}',
                  'sc_accuracy_rho 1',
                  f'sc_accuracy_etot {self.sc_accuracy_etot:g}']
        if self.occupation:
            lines.append(f'occupation_type {self.occupation}')
        lines += ['override_illconditioning .true.', 'elsi_restart read_and_write 500']
        if self.control:
            lines.append(self.control.strip())
        return '\n'.join(lines) + '\n'

    def species_files(self):
        """Species-default file names, one per element: '06_C_default'."""
        elements = dict.fromkeys(s.capitalize() for s in self.structure.symbols)
        return [f'{ELEMENTS.index(el):02d}_{el}_default' for el in elements]

    def _write_files(self):
        self._write_text('geometry.in', self.structure.to_geometry_in())
        species_dir = self.species_dir if self.species_dir.startswith('$') else shlex.quote(self.species_dir)
        cmds = [f'SPECIES={species_dir}',
                '[ -d "$SPECIES" ] || { echo "species_defaults directory not found: \'$SPECIES\'" >&2; exit 1; }',
                'species() { cat ' + ' '.join(f'"$SPECIES/{f}"' for f in self.species_files()) + '; }',
                f'rm -rf {RUN_DIR} && mkdir {RUN_DIR} && cp geometry.in {RUN_DIR}/ && cd {RUN_DIR}']
        for i, xc in enumerate(self.xcs):
            t = self.tag(xc)
            self._write_text(f'control.{t}.in', self.control_in(xc, first=(i == 0)))
            run = f'{self.command} > ../{t}.out'
            if self._reads_restart(i):
                run += '  || true     # stops at sc_iter_limit 0 by design; parse_output checks the energy'
            cmds += [f'{{ cat ../control.{t}.in; species; }} > control.in', run]
        return '\n'.join(cmds) + '\n'

    def _reads_restart(self, i):
        return self.reuse_hf and i > 0

    def parse_output(self):
        """E_HF and E_DFA[n_HF] (Hartree) from workdir/hf_<xc>.out."""
        e_dft, e_hf, converged = {}, None, True
        for i, xc in enumerate(self.xcs):
            out = self.workdir / f'{self.tag(xc)}.out'
            text = out.read_text(errors='replace')
            if _FINISHED not in text and not (self._reads_restart(i) and _STOPPED_AT_LIMIT in text):
                raise RuntimeError(f'{out} did not finish')
            post = _last_ev(text, _POST)
            if post is None:
                raise RuntimeError(f'no "Total energy post-processed" in {out}')
            e_dft[xc] = post / HARTREE_EV
            # HF energy: the SCF summary of a converged run, else the energy of the restart density
            hf = _last_ev(text, _SCF)
            if hf is None:
                hf = _last_ev(text, _UNCORRECTED)
            if i == 0:
                e_hf = hf / HARTREE_EV
                converged = _CONVERGED in text
                continue
            # The Zenodo restart jobs reproduce E_HF to ~1e-3 eV per cell; a density that was not
            # read from the restart (free-atom superposition) is off by eV.
            if abs(hf - e_hf * HARTREE_EV) > 1e-2:
                warnings.warn(f'{out}: HF energy differs from the first job by '
                              f'{hf - e_hf * HARTREE_EV:.2e} eV; was the HF restart read?')
            if not self.reuse_hf:
                converged = converged and _CONVERGED in text
        return HFDFTResult(reference='U' if self.structure.spin else 'R', basis=self.species_dir,
                           e_hf=e_hf, e_dft=e_dft, converged=converged)
