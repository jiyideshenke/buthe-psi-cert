#!/usr/bin/env bash
# Build the Lean package.
#
# Requires Lean 4.36.0 (see lean-toolchain) and Mathlib at the pinned revision
# fc4f59e577feb1a4956671bc04ac18aaaf8cd842 (see lakefile.toml).
#
# NOTE: never run "lake update" here — it unpins Mathlib and breaks the
# reproducibility of this package.  On a fresh clone use the pinned manifest:
#
#   lake exe cache get     # download Mathlib oleans for the pinned revision
#   lake build
#
set -euo pipefail
cd "$(dirname "$0")/.."

if [ ! -d .lake/packages/mathlib ]; then
  echo "Mathlib sources missing; fetching pinned dependency set ..."
  lake exe cache get
fi

lake build
echo "build ok"
