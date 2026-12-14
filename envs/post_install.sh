#!/bin/bash
# Apply source patches to the micromamba envs (idempotent).
#
# The envs are expected to exist (built from envs/environment.yml and
# envs/environment-amr.yml with micromamba); this script only applies the
# API/patches under patches/ to their site-packages / bin files.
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
apply_patch "$M/envs/amr" "$REPO/patches/abricate_megablast.patch"
echo "All patches applied."
