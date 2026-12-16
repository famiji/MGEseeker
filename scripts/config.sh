#!/bin/bash
# Central paths for the MGE pipeline (source this file).
# All locations are derived from the repo location; override with env vars if needed.
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MGE_ROOT=${MGE_ROOT:-$(cd "$SCRIPT_DIR/.." && pwd)}
BASE=${MGE_BASE:-$(cd "$MGE_ROOT/.." && pwd)}
M=${MGE_MAMBA:-$BASE/micromamba}
MGE_DATA=${MGE_DATA:-$BASE/mge_data}

export PATH=$M/envs/mge/bin:$M/envs/amr/bin:$M/envs/tools/bin:$PATH
export PERL5LIB=$(find "$M/envs/amr/lib" -maxdepth 5 -type d -name perl5 2>/dev/null | tr '\n' ':')
export PYTHONPATH=$MGE_ROOT/icefinder-opt/src
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1

export PHISPY_RF_MODEL=${PHISPY_RF_MODEL:-$MGE_DATA/models/phispy_rf500_seed42.joblib}
PVOG_DB=$MGE_DATA/pvog/pvog_consensus.dmnd
TN3_TA_FINDER=${TN3_TA_FINDER:-$MGE_ROOT/tnfinders/tn3-ta-finder/Tn3+TA_finder.py}
PULSE_BIN=${PULSE_BIN:-$BASE/pulse/pulse}
PULSE_DB=${PULSE_DB:-$MGE_DATA/pulse_db}
PLSDB_META_DIR=${PLSDB_META_DIR:-$MGE_DATA/plsdb2025_meta}
PLSDB_TYPING_DB=${PLSDB_TYPING_DB:-$PLSDB_META_DIR/plsdb_typing.sqlite}
