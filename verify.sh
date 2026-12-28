#!/usr/bin/env bash
set -euo pipefail

if [[ -n "${PYTHONOPTIMIZE:-}" && "${PYTHONOPTIMIZE}" != "0" ]]; then
  echo "ERROR: Refusing PYTHONOPTIMIZE=${PYTHONOPTIMIZE}; assertions must remain active." >&2
  exit 1
fi

export PYTHONDONTWRITEBYTECODE=1
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

echo "[1/3] Running master verification suite (recompiled C++17, invariants, 28 tamper tests, SHA-256 manifest)..."
python3 -B scripts/check_all.py

echo "[2/3] Checking bytecode hygiene..."
PYC_COUNT=$(find . -name '*.pyc' -o -name '__pycache__' | wc -l)
if [[ "${PYC_COUNT}" -ne 0 ]]; then
  echo "ERROR: Found ${PYC_COUNT} bytecode artifacts." >&2
  exit 1
fi

echo "[3/3] VERIFY_SH_PASS PYC_COUNT=${PYC_COUNT}"
