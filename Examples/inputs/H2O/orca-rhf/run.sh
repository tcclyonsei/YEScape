#!/bin/bash
set -e
cd "$(dirname "$0")"
ORCA=$(command -v orca)
"$ORCA" hf.inp > hf.out
"$ORCA" pbe.inp > pbe.out
"$ORCA" r2scan.inp > r2scan.out
"$ORCA" b3lyp.inp > b3lyp.out
