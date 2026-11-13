#!/bin/bash
# Initialize all external GitHub submodules and install YESCAPE in editable mode.
set -e
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_ROOT"

echo "[YESCAPE] Initializing Git submodules under external/ ..."
git submodule update --init --recursive

echo "[YESCAPE] Installing YESCAPE in editable mode ..."
pip install -e . --no-build-isolation --no-deps

echo "[YESCAPE] Setup complete."
