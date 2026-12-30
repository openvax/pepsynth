#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if command -v uv >/dev/null 2>&1; then
  uv pip install -e ".[dev]"
else
  python -m pip install -e ".[dev]"
fi
