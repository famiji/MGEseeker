#!/bin/bash
# Build the pVOG consensus DIAMOND database (used to annotate phage-like CDS for PhiSpy).
# Downloads Phigaro's pressed pVOG HMM file (allpvoghmms), emits consensus sequences
# with hmmemit -c, and indexes them with diamond makedb.
# Usage: scripts/build_pvog_db.sh
set -euo pipefail
REPO=$(cd "$(dirname "$0")/.." && pwd)
source "$REPO/scripts/config.sh"
mkdir -p "$MGE_DATA/pvog"
cd "$MGE_DATA/pvog"
if [ ! -f pvog_consensus.dmnd ]; then
  curl -sL -o allpvoghmms http://download.ripcm.com/phigaro/allpvoghmms
  hmmemit -c -o pvog_consensus.faa allpvoghmms
  diamond makedb --in pvog_consensus.faa --db pvog_consensus --quiet
  rm -f allpvoghmms
fi
ls -l pvog_consensus.faa pvog_consensus.dmnd
