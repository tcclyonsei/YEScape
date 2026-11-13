#!/bin/bash
# ==============================================================================
# Periodic DC-DFT (HF-DFT) Workflow in CP2K: Bulk Water (64 H2O molecules)
# ==============================================================================
# Evaluates DC-r2SCAN energy, analytical nuclear forces, and analytical stress
# tensor using:
#   - Truncated Coulomb potential for periodic Hartree-Fock exchange
#   - Auxiliary Density Matrix Method (ADMM) acceleration
#   - &ENERGY_CORRECTION with &RESPONSE_SOLVER
# ==============================================================================
set -e
cd "$(dirname "$0")"

CP2K="${CP2K_COMMAND:-cp2k.psmp}"

echo "==> [CP2K] Running periodic bulk water DC-r2SCAN calculation..."
$CP2K -i cp2k.inp -o cp2k.out

echo "==> [CP2K] Calculation complete! Results saved in cp2k.out"

