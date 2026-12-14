#!/bin/bash
# Compare a batch summary.tsv against tests/golden/summary.tsv.
# Usage: tests/check_golden.sh <summary.tsv>
set -eu
REPO=$(cd "$(dirname "$0")/.." && pwd)
GOLD="$REPO/tests/golden/summary.tsv"
NEW=${1:?usage: check_golden.sh <summary.tsv>}
python3 - "$GOLD" "$NEW" <<'PY'
import sys
def load(p):
    out = {}
    for i, l in enumerate(open(p)):
        if i == 0: continue
        f = l.rstrip('\n').split('\t')
        out[f[0]] = f[1:]
    return out
g, n = load(sys.argv[1]), load(sys.argv[2])
bad = 0
for k in sorted(g):
    if n.get(k) != g[k]:
        print('DIFF', k, 'golden=', g[k], 'new=', n.get(k)); bad += 1
print('golden match: %d/%d' % (len(g) - bad, len(g)))
sys.exit(1 if bad else 0)
PY
