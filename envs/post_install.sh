#!/bin/bash
# Apply source patches to the micromamba `mge` env (idempotent).
#
# Usage: bash envs/post_install.sh
set -u
REPO=$(cd "$(dirname "$0")/.." && pwd)
BASE=${MGE_BASE:-$(cd "$REPO/.." && pwd)}
M=${MGE_MAMBA:-$BASE/micromamba}

apply_patch() {
  local root=$1 p=$2
  if patch -p1 -N --dry-run -d "$root" < "$p" >/dev/null 2>&1; then
    patch -p1 -N -d "$root" < "$p" >/dev/null && echo "applied   $(basename "$p")"
  elif patch -p1 -R --dry-run -d "$root" < "$p" >/dev/null 2>&1; then
    echo "present   $(basename "$p")"
  else
    echo "FAILED    $(basename "$p")" >&2
    exit 1
  fi
}

for p in "$REPO"/patches/isescan_*.patch "$REPO"/patches/integron_*.patch "$REPO"/patches/phispy_*.patch; do
  [ -f "$p" ] || continue
  apply_patch "$M/envs/mge" "$p"
done
echo "All patches applied."
