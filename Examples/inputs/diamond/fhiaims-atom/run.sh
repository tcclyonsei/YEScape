#!/bin/bash
set -e
cd "$(dirname "$0")"
AIMS="${AIMS_COMMAND:-aims.x}"
SPECIES=$AIMS_SPECIES_DIR
[ -d "$SPECIES" ] || { echo "Error: species_defaults directory not found: '$SPECIES'" >&2; exit 1; }

species() {
  cat "$SPECIES"/*_C_* 2>/dev/null || cat "$SPECIES"/C_default 2>/dev/null
}

rm -rf aims_run && mkdir aims_run && cp geometry.in aims_run/ && cd aims_run

# Run HF-DFT with FHI-aims: r2scan
{ cat ../control.hf_r2scan.in; species; } > control.in
$AIMS > ../hf_r2scan.out

# Run HF-DFT with FHI-aims: pbe
{ cat ../control.hf_pbe.in; species; } > control.in
$AIMS > ../hf_pbe.out || true

