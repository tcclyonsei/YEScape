#!/bin/bash
set -e
cd "$(dirname "$0")"
dftd4 coord.xyz --charge 0 --noedisp --param 1.0 0.02734375 0.74707031 3.34667969 --mbdscale 1.0 > d4.out
