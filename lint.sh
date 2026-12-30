#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python}"
if [ -x ".venv/bin/python" ]; then
  PYTHON=".venv/bin/python"
fi
"$PYTHON" -m ruff check pepsynth tests
"$PYTHON" -m ty check --error-on-warning
