#!/bin/bash
set -e
cd "$(dirname "$0")"

CP2K="${CP2K_COMMAND:-cp2k.psmp}"
if ! command -v "$CP2K" &> /dev/null; then
  CP2K="${CP2K_COMMAND:-cp2k.popt}"
fi
if ! command -v "$CP2K" &> /dev/null; then
  CP2K="${CP2K_COMMAND:-cp2k.ssmp}"
fi

# Check CP2K basis set and pseudopotential data paths
if [ -n "$CP2K_DATA_DIR" ]; then
  export CP2K_DATA_DIR="$CP2K_DATA_DIR"
elif [ -d "$HOME/miniconda3/envs/MD/share/cp2k/data" ]; then
  export CP2K_DATA_DIR="$HOME/miniconda3/envs/MD/share/cp2k/data"
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"

echo "==> Running CP2K DC-DFT calculation with $CP2K"
$CP2K -i cp2k.inp > cp2k.out
echo "==> Calculation completed. Check cp2k.out"
