#!/bin/bash
# Backward-compatible wrapper: delegates to `mgeseeker batch`.
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
LIST=${1:?usage: mge_batch.sh <list.txt> <outdir> [jobs]}
OUT=${2:?outdir required}
JOBS=${3:-1}
export PYTHONPATH="$REPO_ROOT${PYTHONPATH:+:$PYTHONPATH}"
exec python3 -m mgeseeker.cli batch -l "$LIST" -o "$OUT" -j "$JOBS"
