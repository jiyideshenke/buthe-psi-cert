#!/usr/bin/env bash
# Axiom-footprint audit: must print only propext / Classical.choice / Quot.sound.
set -euo pipefail
cd "$(dirname "$0")/.."
lake env lean ButheCert/AxiomsCheck.lean
