#!/bin/bash
set -e
cd "$(dirname "$0")"
ulimit -s unlimited 2>/dev/null || true
ORCA=$(command -v orca)
export PATH="$(dirname "$ORCA"):$PATH"
if [ -d "$(dirname "$ORCA")/../lib" ]; then
  export LD_LIBRARY_PATH="$(dirname "$ORCA")/../lib:${LD_LIBRARY_PATH:-}"
fi
if [ -d "/home/bjbowling123/Module/openmpi/bin" ]; then
  export PATH="/home/bjbowling123/Module/openmpi/bin:$PATH"
  export LD_LIBRARY_PATH="/home/bjbowling123/Module/openmpi/lib:${LD_LIBRARY_PATH:-}"
fi
# Clean temporary files from previous runs to prevent file-lock or overwrite conflicts
rm -f hf.tmp* hf.*.tmp* hf.bas* hf.densities* hf.propint* *.tmp*
"$ORCA" hf.inp > hf.out 2>&1
rm -f pbe.tmp* pbe.*.tmp* pbe.bas* pbe.densities* pbe.propint*
"$ORCA" pbe.inp > pbe.out 2>&1 || true  # stops at MaxIter 1 by design
rm -f r2scan.tmp* r2scan.*.tmp* r2scan.bas* r2scan.densities* r2scan.propint*
"$ORCA" r2scan.inp > r2scan.out 2>&1 || true  # stops at MaxIter 1 by design
rm -f b3lyp.tmp* b3lyp.*.tmp* b3lyp.bas* b3lyp.densities* b3lyp.propint*
"$ORCA" b3lyp.inp > b3lyp.out 2>&1 || true  # stops at MaxIter 1 by design
