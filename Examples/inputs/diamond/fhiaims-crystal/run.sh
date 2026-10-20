#!/bin/bash
set -e
cd "$(dirname "$0")"
SPECIES=$AIMS_SPECIES_DIR
[ -d "$SPECIES" ] || { echo "species_defaults directory not found: '$SPECIES'" >&2; exit 1; }
species() { cat "$SPECIES/06_C_default"; }
rm -rf aims_run && mkdir aims_run && cp geometry.in aims_run/ && cd aims_run
{ cat ../control.hf_r2scan.in; species; } > control.in
aims.x > ../hf_r2scan.out
{ cat ../control.hf_pbe.in; species; } > control.in
aims.x > ../hf_pbe.out  || true     # stops at sc_iter_limit 0 by design; parse_output checks the energy
