"""Predict density sensitivity before any HF or DFT run using Yescape.Triage.

Yescape.Triage is a first-class subpackage backed by the `external/triage` Git submodule.
It exposes:
  - `Triage`            : Reaction sensitivity workflow (script writer, runner, and in-process evaluator)
  - `triage_band(S)`    : Sensitivity tier classification (SAFE / LIKELY SAFE / BE CAUTIOUS / BE VERY CAUTIOUS)
  - `classify_coverage` : Element coverage check against GMTKN55 calibration and GFN2-xTB support
  - `launch_webui()`    : Interactive Flask WebUI for chemtriage
  - Direct module access: `Yescape.Triage.predict`, `Yescape.Triage.decompose`, `Yescape.Triage.applicability`

To create the GFN2-xTB / XGBoost environment ("dsxtb") for running predictions:
    conda env create -f external/triage/environment.yml
"""
from Yescape import Structure
from Yescape.Triage import Triage, classify_coverage, triage_band

MODE = 'write'           # 'write' generates run_triage.sh; 'run' executes it immediately

# F2 -> 2 F: species, signed integer stoichiometric coefficient
f2 = Structure(['F', 'F'], [[0, 0, 0], [0, 0, 1.4119]], name='F2')
f = Structure(['F'], [[0, 0, 0]], spin=1, name='F')

# 1. Check element coverage and decision bands directly in Python
cov_status, cov_elements = classify_coverage(f2.symbols)
print(f"Element coverage for F2 -> 2 F: {cov_status} (flagged elements: {cov_elements})")
print(f"Example band for S = 3.5 kcal/mol: {triage_band(3.5)}")

# 2. Generate or run the chemtriage reaction script
job = Triage([(f2, -1), (f, 2)], workdir='triage_f2', mode=MODE)
res = job.execute()
print(f"Generated triage script: {res}")

if MODE == 'run':
    print(res)
    if res.flagged:
        print('S >= 2 kcal/mol: compute the density sensitivity explicitly with PySCF or external codes.')
