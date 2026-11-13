#!/bin/bash
# ==============================================================================
# Two-Step DC-DFT (HF-DFT) Workflow in VASP: Diamond Crystal
# ==============================================================================
# Step 1: Converge periodic Hartree-Fock (HF) and generate WAVECAR.
# Step 2: Non-SCF evaluation of target functionals (r2SCAN, PBE) on the HF density
#         using ALGO = Eigenval (zero further density relaxation).
# ==============================================================================
set -e
cd "$(dirname "$0")"

VASP="${VASP_COMMAND:-vasp_std}"

# 0. Check or prepare POTCAR
if [ ! -s POTCAR ] || grep -q "proprietary" POTCAR 2>/dev/null; then
  if [ -n "$VASP_PP_PATH" ] && [ -f "$VASP_PP_PATH/potpaw_PBE/C/POTCAR" ]; then
    echo "==> Preparing POTCAR from $VASP_PP_PATH/potpaw_PBE/C/POTCAR"
    cat "$VASP_PP_PATH/potpaw_PBE/C/POTCAR" > POTCAR
  elif [ -n "$VASP_PP_PATH" ] && [ -f "$VASP_PP_PATH/C/POTCAR" ]; then
    echo "==> Preparing POTCAR from $VASP_PP_PATH/C/POTCAR"
    cat "$VASP_PP_PATH/C/POTCAR" > POTCAR
  else
    echo "Warning: POTCAR not found or is a placeholder."
    echo "Please set VASP_PP_PATH or provide the Carbon POTCAR directly."
  fi
fi

# 1. Step 1: Run periodic HF calculation
echo "==> [VASP] Step 1: Running HF calculation (generating WAVECAR)..."
rm -rf run_hf && mkdir -p run_hf && cd run_hf
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../INCAR.hf INCAR
$VASP > vasp.out
cp OUTCAR ../hf.out
cd ..

# 2. Step 2: Evaluate r2SCAN on HF density (ALGO = Eigenval)
echo "==> [VASP] Step 2: Evaluating r2SCAN on HF density..."
rm -rf run_hf_r2scan && mkdir -p run_hf_r2scan && cd run_hf_r2scan
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../run_hf/WAVECAR .
cp ../INCAR.hf_r2scan INCAR
$VASP > vasp.out
cp OUTCAR ../hf_r2scan.out
cd ..

# 3. Step 2: Evaluate PBE on HF density (ALGO = Eigenval)
echo "==> [VASP] Step 2: Evaluating PBE on HF density..."
rm -rf run_hf_pbe && mkdir -p run_hf_pbe && cd run_hf_pbe
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../run_hf/WAVECAR .
cp ../INCAR.hf_pbe INCAR
$VASP > vasp.out
cp OUTCAR ../hf_pbe.out
cd ..

echo "==> [VASP] Two-step DC-DFT calculation complete!"

