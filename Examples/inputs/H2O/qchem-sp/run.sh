#!/bin/bash
set -e
cd "$(dirname "$0")"
qchem -nt 4 qchem.inp qchem.out
