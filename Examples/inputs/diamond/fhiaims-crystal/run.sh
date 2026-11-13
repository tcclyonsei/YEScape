#!/bin/bash
# ==============================================================================
# Periodic DC-DFT (HF-DFT) Workflow in FHI-aims: Diamond Crystal
# ==============================================================================
# FHI-aims evaluates the target functional on the converged HF density in a single
# run via the `total_energy_method` tag.
# ==============================================================================
set -e
cd "$(dirname "$0")"

AIMS="${AIMS_COMMAND:-aims.x}"
SPECIES=$AIMS_SPECIES_DIR

if [ -z "$SPECIES" ] || [ ! -d "$SPECIES" ]; then
  echo "Error: AIMS_SPECIES_DIR not set or not a valid directory." >&2
  echo "Please point AIMS_SPECIES_DIR to your species_defaults directory (e.g. defaults_2020/tight)." >&2
  exit 1
fi

species() {
  cat "$SPECIES"/*_C_* 2>/dev/null || cat "$SPECIES"/C_default 2>/dev/null
}

# 1. Evaluate HF-r2SCAN
echo "==> [FHI-aims] Running HF-r2SCAN on diamond..."
rm -rf run_hf_r2scan && mkdir -p run_hf_r2scan && cd run_hf_r2scan
cp ../geometry.in .
{ cat ../control.hf_r2scan.in; species; } > control.in
$AIMS > aims.out
cp aims.out ../hf_r2scan.out
cd ..

# 2. Evaluate HF-PBE
echo "==> [FHI-aims] Running HF-PBE on diamond..."
rm -rf run_hf_pbe && mkdir -p run_hf_pbe && cd run_hf_pbe
cp ../geometry.in .
{ cat ../control.hf_pbe.in; species; } > control.in
$AIMS > aims.out
cp aims.out ../hf_pbe.out
cd ..

echo "==> [FHI-aims] Calculations complete!"

