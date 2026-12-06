#!/usr/bin/env bash
# Re-run the self-produced numerical certificate (Büthe (6.11) correction term).
set -euo pipefail
cd "$(dirname "$0")/.."
python3 cert/buthe_correction_term.py cert/buthe_correction_term.json
