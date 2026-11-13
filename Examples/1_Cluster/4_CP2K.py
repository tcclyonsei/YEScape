"""DC-DFT with CP2K (Cluster / Molecular calculation with analytical forces).

[Note]
CP2K natively supports DC-DFT (Density-Corrected DFT).
Through the `&ENERGY_CORRECTION` section, the target functional (PBE, r2SCAN, etc.)
is evaluated non-self-consistently on the converged Hartree-Fock (HF) density,
and analytic nuclear forces can be calculated directly via the Z-vector
response solver (`&RESPONSE_SOLVER`).

--------------------------------------------------------------------------------------
Key CP2K settings for molecular/cluster DC-DFT calculations:
--------------------------------------------------------------------------------------
1. Global settings and analytical forces:
   - RUN_TYPE ENERGY_FORCE
   - &PRINT &FORCES &END FORCES

2. HF calculation and ADMM (Auxiliary Density Matrix Method) acceleration:
   - Base SCF functional is pure Hartree-Fock:
     &XC
       &XC_FUNCTIONAL NONE &END
       &HF
         FRACTION 1.0
         &INTERACTION_POTENTIAL
           POTENTIAL_TYPE COULOMB
         &END
       &END HF
     &END XC
   - &AUXILIARY_DENSITY_MATRIX_METHOD: To significantly reduce the computational
     cost of 100% Exact Exchange, auxiliary fitting basis sets (ADMM, e.g. cFIT3)
     accelerate the construction of the Fock matrix.

3. DC-DFT energy correction and Response Solver:
   - &ENERGY_CORRECTION
       ENERGY_FUNCTIONAL DCDFT
       &RESPONSE_SOLVER
         METHOD MO_SOLVER
         PRECONDITIONER FULL_ALL
       &END RESPONSE_SOLVER
       &XC
         &XC_FUNCTIONAL
           &GGA_X_PBE &END
           &GGA_C_PBE &END
         &END
       &END XC
     &END ENERGY_CORRECTION

4. Non-periodic isolated molecule (Cluster) treatment:
   - &POISSON
       PERIODIC NONE
       POISSON_SOLVER MT    # Martyna-Tuckerman solver for isolated systems
     &END POISSON
   - &CELL ABC 20.0 20.0 20.0 PERIODIC NONE &END CELL
--------------------------------------------------------------------------------------
"""
from __future__ import annotations

import os
import re
from pathlib import Path

from Yescape import Structure

# CP2K supported target functional block templates
CP2K_XC_SECTIONS = {
    'pbe': """        &XC_FUNCTIONAL
          &GGA_X_PBE
          &END
          &GGA_C_PBE
          &END
        &END""",
    'r2scan': """        &XC_FUNCTIONAL
          &MGGA_X_R2SCAN
          &END
          &MGGA_C_R2SCAN
          &END
        &END""",
    'b3lyp': """        &XC_FUNCTIONAL
          &LYP
          &END
          &BECKE88
          &END
        &END""",
}

# Default element-wise GTH basis and potential mappings (for common molecules such as H2O)
DEFAULT_KINDS = {
    'H': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q1',
    },
    'O': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q6',
    },
    'C': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q4',
    },
    'N': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q5',
    },
    'F': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q7',
    },
    'Cl': {
        'basis': 'TZV2P-GTH',
        'aux_fit': 'cFIT3',
        'potential': 'GTH-PBE-q7',
    },
}


def write_cp2k_cluster_input(
    workdir: Path | str,
    structure: Structure,
    xc: str = 'pbe',
    project_name: str | None = None,
    box_size: float = 20.0,
    cutoff: int = 600,
    rel_cutoff: int = 40,
    calc_forces: bool = True,
) -> Path:
    """Generate cp2k.inp input file and run.sh script for native CP2K execution."""
    workdir = Path(workdir)
    workdir.mkdir(parents=True, exist_ok=True)
    proj = project_name or f"{structure.name}_dcdft"

    xc_key = re.sub(r'[-_\s]', '', xc.lower())
    xc_block = CP2K_XC_SECTIONS.get(xc_key, CP2K_XC_SECTIONS['pbe'])

    is_open_shell = structure.spin != 0
    multiplicity = structure.spin + 1

    coord_lines = [f"{s:<4s} {xyz[0]:16.8f} {xyz[1]:16.8f} {xyz[2]:16.8f}"
                   for s, xyz in zip(structure.symbols, structure.coords)]

    species = list(dict.fromkeys(structure.symbols))
    kind_blocks = []
    for sp in species:
        info = DEFAULT_KINDS.get(sp, {
            'basis': 'TZV2P-GTH',
            'aux_fit': 'cFIT3',
            'potential': f'GTH-PBE-q{max(1, structure.numbers[structure.symbols.index(sp)] % 8)}',
        })
        kind_blocks.append(f"""    &KIND {sp}
      BASIS_SET {info['basis']}
      BASIS_SET AUX_FIT {info['aux_fit']}
      POTENTIAL {info['potential']}
    &END KIND""")

    inp_content = f"""&GLOBAL
  PROJECT {proj}
  RUN_TYPE {'ENERGY_FORCE' if calc_forces else 'ENERGY'}
  PRINT_LEVEL MEDIUM
&END GLOBAL

&FORCE_EVAL
  METHOD QS
  &DFT
    {'LSD' if is_open_shell else ''}
    CHARGE {structure.charge}
    MULTIPLICITY {multiplicity}

    BASIS_SET_FILE_NAME GTH_BASIS_SETS
    BASIS_SET_FILE_NAME BASIS_ADMM
    POTENTIAL_FILE_NAME GTH_POTENTIALS

    &AUXILIARY_DENSITY_MATRIX_METHOD
      METHOD BASIS_PROJECTION
      ADMM_PURIFICATION_METHOD NONE
      EXCH_CORRECTION_FUNC PBEX
    &END AUXILIARY_DENSITY_MATRIX_METHOD

    &MGRID
      CUTOFF {cutoff}
      REL_CUTOFF {rel_cutoff}
      NGRIDS 4
    &END MGRID

    &QS
      METHOD GPW
      EPS_DEFAULT 1.0E-10
    &END QS

    &SCF
      SCF_GUESS ATOMIC
      EPS_SCF 1.0E-8
      MAX_SCF 100
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_ALL
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-8
        MAX_SCF 20
      &END OUTER_SCF
    &END SCF

    # Native DC-DFT Energy Correction Block
    &ENERGY_CORRECTION
      ENERGY_FUNCTIONAL DCDFT
      EPS_DEFAULT 1.0E-10
      &RESPONSE_SOLVER
        METHOD MO_SOLVER
        PRECONDITIONER FULL_ALL
      &END RESPONSE_SOLVER
      &XC
{xc_block}
      &END XC
    &END ENERGY_CORRECTION

    # SCF Base Functional = Pure Hartree-Fock (Fraction 1.0)
    &XC
      &XC_FUNCTIONAL NONE
      &END
      &HF
        FRACTION 1.0
        &INTERACTION_POTENTIAL
          POTENTIAL_TYPE COULOMB
        &END
      &END HF
    &END XC

    # Isolated Molecule (Cluster) Poisson Solver
    &POISSON
      PERIODIC NONE
      POISSON_SOLVER MT
    &END POISSON
  &END DFT

  &SUBSYS
    &CELL
      ABC {box_size:.1f} {box_size:.1f} {box_size:.1f}
      PERIODIC NONE
    &END CELL
    &TOPOLOGY
      &CENTER_COORDINATES ON
      &END CENTER_COORDINATES
    &END TOPOLOGY
    &COORD
{chr(10).join(coord_lines)}
    &END COORD

{chr(10).join(kind_blocks)}
  &END SUBSYS

  &PRINT
    &FORCES
    &END FORCES
  &END PRINT
&END FORCE_EVAL
"""
    inp_file = workdir / 'cp2k.inp'
    inp_file.write_text(inp_content)

    # Write run.sh script
    run_sh = f"""#!/bin/bash
set -e
cd "$(dirname "$0")"

CP2K="${{CP2K_COMMAND:-cp2k.psmp}}"
if ! command -v "$CP2K" &> /dev/null; then
  CP2K="${{CP2K_COMMAND:-cp2k.popt}}"
fi
if ! command -v "$CP2K" &> /dev/null; then
  CP2K="${{CP2K_COMMAND:-cp2k.ssmp}}"
fi

# Check CP2K basis set and pseudopotential data paths
if [ -n "$CP2K_DATA_DIR" ]; then
  export CP2K_DATA_DIR="$CP2K_DATA_DIR"
elif [ -d "$HOME/miniconda3/envs/MD/share/cp2k/data" ]; then
  export CP2K_DATA_DIR="$HOME/miniconda3/envs/MD/share/cp2k/data"
fi

export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"

echo "==> Running CP2K DC-DFT calculation with $CP2K"
$CP2K -i cp2k.inp > cp2k.out
echo "==> Calculation completed. Check cp2k.out"
"""
    script_file = workdir / 'run.sh'
    script_file.write_text(run_sh)

    return script_file


def parse_cp2k_output(out_path: Path | str) -> dict:
    """Parse final energy (Hartree) and atomic analytical forces (Hartree/Bohr) from CP2K output."""
    text = Path(out_path).read_text(errors='replace')

    # 1. Parse total energy
    energy_hits = re.findall(r'Total\s+FORCE_EVAL\s*\(\s*\w+\s*\)\s*energy\s*\[a\.u\.\]:\s*([-+]?\d+\.\d+)', text)
    if not energy_hits:
        energy_hits = re.findall(r'ENERGY\|\s*Total\s+FORCE_EVAL\s*.*:\s*([-+]?\d+\.\d+)', text)
    energy = float(energy_hits[-1]) if energy_hits else None

    # 2. Parse forces
    forces = []
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if 'ATOMIC FORCES in [a.u.]' in line:
            for f_line in lines[i + 3:]:
                if f_line.strip().startswith('SUM OF ATOMIC FORCES') or not f_line.strip():
                    break
                parts = f_line.split()
                if len(parts) >= 6 and parts[0].isdigit():
                    forces.append([float(parts[3]), float(parts[4]), float(parts[5])])

    return {
        'energy': energy,
        'forces': forces if forces else None,
    }


# ------------------------------------------------------------------------------------
# Example execution: Water molecule (H2O) cluster DC-PBE calculation
# ------------------------------------------------------------------------------------
if __name__ == '__main__':
    STRUC = Path(__file__).resolve().parent.parent / 'structures'
    water = Structure.from_xyz(STRUC / 'H2O.xyz')

    print("=" * 70)
    print("CP2K Molecular DC-DFT (Energy & Analytical Forces) Input Generation Example")
    print("=" * 70)
    print("In native CP2K, `&ENERGY_CORRECTION` and `&RESPONSE_SOLVER` enable")
    print("evaluating target functional energies and analytical forces on the converged HF density.\n")

    workdir = Path('cp2k_h2o_cluster')
    script = write_cp2k_cluster_input(
        workdir=workdir,
        structure=water,
        xc='pbe',
        project_name='H2O_DC_PBE',
        box_size=20.0,
        calc_forces=True,
    )

    print(f"1. Input file and execution script generated: {script}")
    print(f"   - Input file : {workdir / 'cp2k.inp'}")
    print(f"   - Run script : {script}")

    print("\n[Execution command on cluster or machine with CP2K installed]")
    print(f"  cd {workdir} && bash run.sh")

    print("\n[Example parsing results in Python after calculation completes]")
    print(f"""
    from Examples.1_Cluster.4_CP2K import parse_cp2k_output
    
    result = parse_cp2k_output('{workdir}/cp2k.out')
    print(f"HF-PBE Total Energy : {{result['energy']:.8f}} Hartree")
    print("Atomic Forces (Hartree/Bohr):")
    for s, f in zip(water.symbols, result['forces']):
        print(f"  {{s:<2s}} : {{f[0]:12.8f}} {{f[1]:12.8f}} {{f[2]:12.8f}}")
    """)


