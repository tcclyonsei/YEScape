#!/bin/bash
set -e
cd "$(dirname "$0")"
VASP="${VASP_COMMAND:-vasp_std}"
POTCAR_DIR=$VASP_PP_PATH

# Check or construct POTCAR
if [ ! -f POTCAR ]; then
  if [ -n "$POTCAR_DIR" ] && [ -d "$POTCAR_DIR" ]; then
    cat "$POTCAR_DIR/C/POTCAR" > POTCAR
  else
    echo "Error: POTCAR not found in workdir and POTCAR_DIR '$POTCAR_DIR' not accessible." >&2
    exit 1
  fi
fi

# 1. Run HF calculation
echo "==> [pyDC/VASP] Running HF calculation"
rm -rf hf && mkdir hf && cd hf
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../INCAR.hf INCAR
$VASP > vasp.out
cp OUTCAR ../hf.out 2>/dev/null || true
cd ..

# 2. Run HF-DFT: r2scan on HF density
echo "==> [pyDC/VASP] Running hf_r2scan"
rm -rf hf_r2scan && mkdir hf_r2scan && cd hf_r2scan
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../hf/WAVECAR .
cp ../INCAR.hf_r2scan INCAR
$VASP > vasp.out
cp OUTCAR ../hf_r2scan.out 2>/dev/null || true
cd ..

# 2. Run HF-DFT: pbe on HF density
echo "==> [pyDC/VASP] Running hf_pbe"
rm -rf hf_pbe && mkdir hf_pbe && cd hf_pbe
ln -sf ../POSCAR ../KPOINTS ../POTCAR .
cp ../hf/WAVECAR .
cp ../INCAR.hf_pbe INCAR
$VASP > vasp.out
cp OUTCAR ../hf_pbe.out 2>/dev/null || true
cd ..

