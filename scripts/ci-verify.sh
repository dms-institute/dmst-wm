#!/usr/bin/env bash
# Run in a disposable development checkout. No deployment.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.."
if [ "$#" -ne 1 ]; then echo 'Usage: bash scripts/ci-verify.sh /path/to/world-model' >&2; exit 2; fi
checker="$1/tools/wmfs.py"
test -f "$checker"
python3 "$checker" check DMST_WM
python3 "$checker" check Physics_WM
