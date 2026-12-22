#!/usr/bin/env bash
# MGEseeker automated installer.
# Usage: ./install.sh [INSTALL_DIR] [--skip-db]
set -euo pipefail

REPO_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MGE_BASE=""
SKIP_DB=0

for arg in "$@"; do
  case "$arg" in
    --skip-db) SKIP_DB=1 ;;
    -h|--help)
      echo "Usage: ./install.sh [INSTALL_DIR] [--skip-db]"
      echo "  INSTALL_DIR  Base directory for environments, binaries and databases (default: parent of repo)"
      echo "  --skip-db    Skip downloading/building databases"
      exit 0
      ;;
    *) MGE_BASE="$arg" ;;
  esac
done

MGE_BASE=${MGE_BASE:-$(cd "$REPO_ROOT/.." && pwd)}
MGE_BASE=$(mkdir -p "$MGE_BASE" && cd "$MGE_BASE" && pwd)
MGE_MAMBA="$MGE_BASE/micromamba"
MGE_DATA="$MGE_BASE/mge_data"

echo "==> Installing MGEseeker into: $MGE_BASE"
mkdir -p "$MGE_MAMBA" "$MGE_BASE/pulse" "$MGE_BASE/fuse" \
  "$MGE_DATA"/{models,pvog,plsdb2025_meta,pulse_db,fuse_db}

if [ ! -x "$MGE_MAMBA/bin/micromamba" ]; then
  echo "==> Downloading portable runtime..."
  curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -C "$MGE_MAMBA" -xj bin/micromamba
fi

export MAMBA_ROOT_PREFIX="$MGE_MAMBA"
export MGE_ROOT="$REPO_ROOT"
export MGE_BASE MGE_MAMBA MGE_DATA

if [ -z "${PIP_INDEX_URL:-}" ]; then
  if curl -fsSI --max-time 3 https://pypi.org/simple/ >/dev/null 2>&1; then
    export PIP_INDEX_URL="https://pypi.org/simple"
  elif curl -fsSI --max-time 3 https://pypi.tuna.tsinghua.edu.cn/simple/ >/dev/null 2>&1; then
    export PIP_INDEX_URL="https://pypi.tuna.tsinghua.edu.cn/simple"
    echo "==> Using PyPI mirror: $PIP_INDEX_URL"
  elif curl -fsSI --max-time 3 https://mirrors.aliyun.com/pypi/simple/ >/dev/null 2>&1; then
    export PIP_INDEX_URL="https://mirrors.aliyun.com/pypi/simple"
    echo "==> Using PyPI mirror: $PIP_INDEX_URL"
  fi
fi

if [ ! -d "$MGE_MAMBA/envs/mge" ]; then
  echo "==> Creating environment..."
  "$MGE_MAMBA/bin/micromamba" create -y --no-pyc -p "$MGE_MAMBA/envs/mge" -f "$REPO_ROOT/envs/environment.yml"
  "$MGE_MAMBA/bin/micromamba" clean --all -y >/dev/null 2>&1 || true
fi

echo "==> Applying patches..."
bash "$REPO_ROOT/envs/post_install.sh"

if [ ! -x "$MGE_BASE/pulse/pulse" ]; then
  echo "==> Downloading Pulse..."
  curl -Ls -o "$MGE_BASE/pulse/pulse" \
    https://github.com/famiji/pulse/releases/latest/download/pulse-linux-amd64
  chmod +x "$MGE_BASE/pulse/pulse"
fi

if [ ! -x "$MGE_BASE/fuse/fuse" ]; then
  echo "==> Downloading Fuse..."
  curl -Ls -o /tmp/mgeseeker_fuse.tar.gz \
    https://github.com/famiji/fuse/releases/download/v1.0.1/fuse_1.0.1_Linux_x86_64.tar.gz
  tar xzf /tmp/mgeseeker_fuse.tar.gz -C "$MGE_BASE/fuse" fuse
  rm -f /tmp/mgeseeker_fuse.tar.gz
  chmod +x "$MGE_BASE/fuse/fuse"
fi

echo "==> Installing mgeseeker CLI..."
"$MGE_MAMBA/envs/mge/bin/python" -m pip install -q -e "$REPO_ROOT"

if [ "$SKIP_DB" -eq 0 ]; then
  echo "==> Downloading and building databases..."
  PLSDB_DIR="$MGE_DATA/pulse_db/plsdb"
  mkdir -p "$PLSDB_DIR"
  if [ ! -f "$PLSDB_DIR/sequences.nin" ]; then
    curl -Ls -o /tmp/plsdb_blastdb.tar.gz \
      https://github.com/famiji/MGEseeker/releases/latest/download/plsdb_blastdb.tar.gz || true
    if [ -s /tmp/plsdb_blastdb.tar.gz ]; then
      tar xzf /tmp/plsdb_blastdb.tar.gz -C "$PLSDB_DIR"
    fi
    rm -f /tmp/plsdb_blastdb.tar.gz
  fi
  if [ ! -f "$PLSDB_DIR/sequences.msh" ]; then
    curl -Ls -o "$PLSDB_DIR/sequences.msh" \
      https://github.com/famiji/MGEseeker/releases/latest/download/sequences.msh || true
  fi
  if [ -f "$PLSDB_DIR/sequences.nin" ] && [ -s "$PLSDB_DIR/sequences.msh" ]; then
    bash "$REPO_ROOT/scripts/build_pvog_db.sh"
    bash "$REPO_ROOT/scripts/build_isfinder_db.sh"
  else
    "$MGE_MAMBA/envs/mge/bin/mgeseeker" db --china --segs 1
  fi
  if [ ! -f "$MGE_DATA/plsdb2025_meta/plsdb_typing.sqlite" ]; then
    curl -Ls -o "$MGE_DATA/plsdb2025_meta/plsdb_typing.sqlite" \
      https://github.com/famiji/MGEseeker/releases/latest/download/plsdb_typing.sqlite
  fi
  if [ ! -s "$MGE_DATA/plsdb2025_meta/plsdb_typing.sqlite" ]; then
    curl -Ls -o /tmp/plsdb2025_meta.tar.gz \
      https://ccb-microbe.cs.uni-saarland.de/plsdb2025/download_meta.tar.gz
    tar xzf /tmp/plsdb2025_meta.tar.gz -C "$MGE_DATA/plsdb2025_meta" \
      typing.csv plasmidfinder.csv
    rm -f /tmp/plsdb2025_meta.tar.gz
    "$MGE_MAMBA/envs/mge/bin/python" "$REPO_ROOT/scripts/build_plsdb_typing_db.py" \
      --meta-dir "$MGE_DATA/plsdb2025_meta"
  fi
fi

echo "==> Verifying installation..."
"$MGE_MAMBA/envs/mge/bin/mgeseeker" check || true
echo ""
echo "Done. Add mgeseeker to your PATH with:"
echo "  export MGE_BASE=\"$MGE_BASE\""
echo "  export PATH=\"$MGE_MAMBA/envs/mge/bin:\$PATH\""
