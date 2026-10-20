#!/bin/bash
set -e
cd "$(dirname "$0")"
qchem -nt 1 qchem.inp qchem.out
