#!/bin/bash
# Backward-compatible wrapper: delegates to `mgeseeker run`.
set -euo pipefail
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
GENOME=${1:?usage: mge_pipeline.sh <genome.fna.gz> <workdir>}
WORKDIR=${2:?workdir required}
export PYTHONPATH="$REPO_ROOT${PYTHONPATH:+:$PYTHONPATH}"
exec python3 -m mgeseeker.cli run -i "$GENOME" -o "$WORKDIR"
