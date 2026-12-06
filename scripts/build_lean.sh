#!/usr/bin/env bash
# Build the Lean package (Lean 4.36.0 + Mathlib, revision fc4f59e577feb1a4956671bc04ac18aaaf8cd842).
set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -d .lake/packages/mathlib ]; then
  echo "fetching Mathlib ..."
  lake update
  lake exe cache get
fi

lake build
echo "build ok"
