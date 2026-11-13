"""Yescape.Triage: Full integration with chemtriage (https://github.com/mhyeok1/triage).

Promoting Triage to a first-class subpackage (`Yescape.Triage`) exposes:
1. `Triage` / `TriageResult`: Reaction density-sensitivity workflow runner supporting both
   in-process Python evaluation (when `tblite` and `xgboost` are installed in the active
   environment) and cross-environment script execution (`mode='write'` / `mode='run'`).
2. Pure-Python utilities always available without `tblite`:
   - `triage_band(S)`: Classify sensitivity S (kcal/mol) into decision bands (`BANDS`)
   - `classify_coverage(symbols)`: Element coverage check (`calibrated`, `transfer`, `untested`)
   - `LEVERS`, `BANDS`, `CALIBRATED_ELEMENTS`, `SUPPORTED_ELEMENTS`
3. Direct dynamic bindings to `external/triage` (`predict`, `compute_gfn2_xtb`, `webui`,
   `decompose`, `applicability`, `aggregate`, `launch_webui`), so updating the
   `external/triage` submodule immediately unlocks new `triage` features and model versions
   with zero wrapper restrictions.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import importlib.util
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

from ..base import BashTranspiler

FLAG = 2.0  # kcal/mol threshold for density-sensitivity flag

BANDS = [
    (1.0,  "SAFE",             "Standard DFA is fine."),
    (2.0,  "LIKELY SAFE",      "Standard DFA is usually fine; check if borderline."),
    (4.0,  "BE CAUTIOUS",      "Run a quick HF-DFT or hybrid check."),
    (1e9,  "BE VERY CAUTIOUS", "Likely density-sensitive; use HF-DFT / DC-DFT / hybrid."),
]

LEVERS = {
    "bond_rearrangement": ("Bond rearrangement", ["abs_d_W_sum", "d_W_frob", "abs_d_n_eff_bonds", "abs_d_CN_mean"]),
    "near_degeneracy":    ("Near-degeneracy",    ["abs_d_gap", "max_b_gap", "abs_d_F_fod", "max_f_fod", "abs_d_S_occ"]),
    "charge_anisotropy":  ("Charge anisotropy",  ["abs_d_q_max", "abs_d_q_std", "abs_d_q_range", "abs_d_mu", "abs_d_alpha"]),
    "size":               ("System size",        ["N_total"]),
}

CALIBRATED_ELEMENTS = frozenset({
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
    "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Sn", "Sb", "Te", "I", "Xe",
})

SUPPORTED_ELEMENTS = frozenset({
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar",
    "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu",
    "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
})


def triage_band(S: float) -> tuple[str, str]:
    """Return `(tier_label, advice)` for a predicted density sensitivity `S` (kcal/mol)."""
    for thr, label, msg in BANDS:
        if S < thr:
            return label, msg
    return BANDS[-1][1], BANDS[-1][2]


def classify_coverage(symbols) -> tuple[str, list[str]]:
    """Classify element coverage against the GMTKN55 training set and GFN2-xTB parameter set.

    Returns
    -------
    (status, flagged_elements) : tuple[str, list[str]]
        status is `'calibrated'`, `'transfer'`, or `'untested'`.
    """
    elset = {str(s).capitalize() for s in symbols}
    unsupported = sorted(elset - SUPPORTED_ELEMENTS)
    if unsupported:
        return "untested", unsupported
    uncalibrated = sorted(elset - CALIBRATED_ELEMENTS)
    if uncalibrated:
        return "transfer", uncalibrated
    return "calibrated", []


def _find_triage_dir(triage_dir: str | Path | None = None) -> Path:
    """Resolve chemtriage directory with automatic resolution to the `external/triage` submodule."""
    if triage_dir:
        return Path(triage_dir).expanduser()

    if 'TRIAGE_DIR' in os.environ:
        return Path(os.environ['TRIAGE_DIR']).expanduser()

    submodule_path = Path(__file__).resolve().parent.parent.parent / 'external' / 'triage'
    if (submodule_path / 'predict.py').exists():
        return submodule_path

    home_path = Path.home() / 'triage'
    if (home_path / 'predict.py').exists():
        return home_path

    return submodule_path


def _find_triage_command(command: str | None = None) -> str:
    """Resolve Python command for running chemtriage (prefers dsxtb conda environment if present)."""
    if command:
        return command
    if 'TRIAGE_PYTHON' in os.environ:
        return os.environ['TRIAGE_PYTHON']
    if shutil.which('conda'):
        return 'conda run --no-capture-output -n dsxtb python'
    return 'python'


_MODULE_CACHE: dict[str, object] = {}


def load_triage_module(module_name: str = 'predict', triage_dir: str | Path | None = None):
    """Dynamically load a Python module (`predict`, `compute_gfn2_xtb`, `webui`) from `external/triage`.

    This allows direct in-process access to every function, model object, and constant in the
    underlying `triage` submodule without copying or pinning its code.
    """
    tdir = _find_triage_dir(triage_dir).resolve()
    cache_key = f"{tdir}:{module_name}"
    if cache_key in _MODULE_CACHE:
        return _MODULE_CACHE[cache_key]

    file_path = tdir / f"{module_name}.py"
    if not file_path.exists():
        raise FileNotFoundError(
            f"Could not find {file_path}. Run `Yescape.init_submodules()` or "
            "`git submodule update --init --recursive` to fetch external/triage."
        )

    tdir_str = str(tdir)
    if tdir_str not in sys.path:
        sys.path.insert(0, tdir_str)

    spec = importlib.util.spec_from_file_location(f"yescape_ext_triage_{module_name}", file_path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    _MODULE_CACHE[cache_key] = mod
    return mod


def launch_webui(host: str = '127.0.0.1', port: int = 8000, triage_dir: str | Path | None = None,
                 command: str | None = None):
    """Launch the interactive chemtriage Flask WebUI from `external/triage/webui.py`."""
    tdir = _find_triage_dir(triage_dir).resolve()
    webui_path = tdir / 'webui.py'
    if not webui_path.exists():
        raise FileNotFoundError(f"webui.py not found in {tdir}")

    try:
        webui = load_triage_module('webui', tdir)
        webui.app.run(host=host, port=port, debug=False)
    except ImportError:
        cmd = _find_triage_command(command)
        full_cmd = f"{cmd} {shlex.quote(str(webui_path))} --host {shlex.quote(host)} --port {int(port)}"
        subprocess.run(full_cmd, shell=True, cwd=tdir, check=True)


@dataclass
class TriageResult:
    S: float                                      # predicted density sensitivity (kcal/mol)
    tier: str                                     # SAFE / LIKELY SAFE / BE CAUTIOUS / BE VERY CAUTIOUS
    applicability: str = None                     # how close the reaction is to the GMTKN55 training data
    advice: str = None                            # recommended action based on tier
    levers: dict = field(default_factory=dict)    # TreeSHAP decomposition into 4 physical levers (kcal/mol)
    base_value: float = None                      # TreeSHAP base value (kcal/mol)
    balance_warning: str = None                   # stoichiometry / charge imbalance warning if any
    coverage: str = None                          # calibrated / transfer / untested
    raw_output: str = None                        # full CLI or in-process report

    @property
    def flagged(self) -> bool:
        """True when the quantity should be sent to an explicit sensitivity check (S >= 2.0 kcal/mol)."""
        return self.S >= FLAG

    def __str__(self) -> str:
        lines = [f"TriageResult: S = {self.S:.2f} kcal/mol  [{self.tier}]  (flagged={self.flagged})"]
        if self.applicability:
            lines.append(f"  applicability : {self.applicability}")
        if self.levers:
            lever_str = ", ".join(f"{k}={v:+.2f}" for k, v in self.levers.items())
            lines.append(f"  levers (SHAP) : {lever_str}")
        if self.balance_warning:
            lines.append(f"  warning       : {self.balance_warning}")
        return "\n".join(lines)


class Triage(BashTranspiler):
    """Density-sensitivity prediction and TreeSHAP attribution for a chemical reaction.

    Parameters
    ----------
    reaction : list of (Structure, coeff) or (Structure, coeff, Z)
        Reaction stoichiometry with signed integer coefficients, e.g.
        `[(f2, -1), (f, 2)]` for `F2 -> 2 F`.
        `Z` is the number of formula units per unit cell (for periodic solids only).
    triage_dir : str or Path, optional
        Directory containing `predict.py` (default: `<repo_root>/external/triage`).
    workdir : str or Path, default 'triage'
        Working directory where reaction `.xyz` files and `run_triage.sh` are written.
    mode : {'write', 'run'}, default 'write'
        `'write'` writes `.xyz` files and `run_triage.sh`; `'run'` executes the script
        and returns a `TriageResult`.
    command : str, optional
        Python launcher command (defaults to `$TRIAGE_PYTHON` or `conda run -n dsxtb python`).
    """
    default_command = 'python'
    script_name = 'run_triage.sh'

    def __init__(self, reaction, triage_dir=None, *, workdir='triage', mode='write', command=None):
        if command is None:
            command = _find_triage_command(None)
        super().__init__(workdir, mode, command)
        self.reaction = [tuple(r) for r in reaction]
        for st, coeff, *z in self.reaction:
            if int(coeff) != coeff or coeff == 0:
                raise ValueError(f'coefficient of {st.name} must be a nonzero integer, got {coeff}')
            if z and not st.periodic:
                raise ValueError(f'Z is only for periodic species ({st.name})')
        self.triage_dir = os.path.expanduser(str(_find_triage_dir(triage_dir)))

    @property
    def coverage(self) -> tuple[str, list[str]]:
        """Check element coverage across all species in the reaction."""
        all_symbols = [s for st, *_ in self.reaction for s in st.symbols]
        return classify_coverage(all_symbols)

    def _write_files(self):
        tokens = []
        for i, (st, coeff, *z) in enumerate(self.reaction):
            name = f'{i + 1}_' + re.sub(r'[^A-Za-z0-9+-]+', '_', st.name) + '.xyz'
            self._write_text(name, st.to_xyz())
            tokens.append(f'{name}:{st.charge}:{st.spin}:{int(coeff):+d}' + (f':{z[0]}' if z else ''))
        predict_file = Path(self.triage_dir) / 'predict.py'
        predict = shlex.quote(str(predict_file))
        return f'{self.command} {predict} {" ".join(tokens)} > triage.out\n'

    def parse_output(self) -> TriageResult:
        text = (self.workdir / 'triage.out').read_text(encoding='utf-8')
        s = re.search(r'predicted density sensitivity\s+S\s*=\s*(-?\d+\.\d+)', text)
        if s is None:
            err = re.search(r'ERROR:.*', text)
            raise RuntimeError(err.group(0) if err else f'no prediction in {self.workdir / "triage.out"}')
        s_val = float(s.group(1))
        tier_match = re.search(r'->\s*\[([A-Z ]+)\]\s*(.*)', text)
        tier = tier_match.group(1).strip() if tier_match else triage_band(s_val)[0]
        advice = tier_match.group(2).strip() if tier_match and tier_match.group(2) else triage_band(s_val)[1]
        appl = re.search(r'applicability:\s*(.+)', text)
        warn = re.search(r'WARNING:\s*(.+)', text)

        # Parse TreeSHAP lever decomposition if present in output
        levers = {}
        base_val = None
        base_m = re.search(r'why \(TreeSHAP, base = ([+-]?\d+\.\d+) kcal/mol\):', text)
        if base_m:
            base_val = float(base_m.group(1))
        for key, (label, _) in LEVERS.items():
            lm = re.search(rf'{re.escape(label)}\s+([+-]\d+\.\d+)\s+kcal/mol', text)
            if lm:
                levers[key] = float(lm.group(1))

        cov_status, _ = self.coverage
        return TriageResult(
            S=s_val,
            tier=tier,
            applicability=appl.group(1).strip() if appl else None,
            advice=advice,
            levers=levers,
            base_value=base_val,
            balance_warning=warn.group(1).strip() if warn else None,
            coverage=cov_status,
            raw_output=text,
        )

    def evaluate_inprocess(self) -> TriageResult:
        """Evaluate the reaction directly in-process using `external/triage/predict.py`.

        Requires `tblite`, `xgboost`, and `joblib` to be installed in the active Python environment.
        """
        import tempfile
        import numpy as np

        pred_mod = load_triage_module('predict', self.triage_dir)
        recs, stoich = [], []
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            for i, (st, coeff, *z) in enumerate(self.reaction):
                xyz_file = tmp_path / f"{i + 1}_{st.name}.xyz"
                xyz_file.write_text(st.to_xyz(), encoding='utf-8')
                z_val = int(z[0]) if z else 1
                recs.append(pred_mod.rich_record(str(xyz_file), st.charge, st.spin, z=z_val))
                stoich.append(int(coeff))

        bal_warn = pred_mod.balance_error(recs, stoich)
        x = pred_mod.aggregate(recs, stoich)
        S = float(np.clip(pred_mod.MODEL.predict(x.reshape(1, -1))[0], 0.0, None))
        tier, advice = pred_mod.triage(S)
        _, _, appl_msg = pred_mod.applicability(x)
        base, groups, _ = pred_mod.decompose(x)
        cov_status, _ = self.coverage
        return TriageResult(
            S=S,
            tier=tier,
            applicability=appl_msg,
            advice=advice,
            levers={k: float(v) for k, v in groups.items()},
            base_value=float(base),
            balance_warning=bal_warn,
            coverage=cov_status,
        )


Triage.Triage = Triage
Triage.TriageResult = TriageResult
Triage.FLAG = FLAG
Triage.BANDS = BANDS
Triage.LEVERS = LEVERS
Triage.CALIBRATED_ELEMENTS = CALIBRATED_ELEMENTS
Triage.SUPPORTED_ELEMENTS = SUPPORTED_ELEMENTS
Triage.triage_band = staticmethod(triage_band)
Triage.classify_coverage = staticmethod(classify_coverage)
Triage.load_triage_module = staticmethod(load_triage_module)
Triage.launch_webui = staticmethod(launch_webui)

TriageTranspiler = Triage

