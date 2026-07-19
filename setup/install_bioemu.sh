#!/usr/bin/env bash
# Install BioEmu (Lewis et al., Science 2025)
# Pinned commit: 945ac453170f5d69057753d528fe5e58f104c29d
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"
REPO_DIR="$TARGET_DIR/bioemu"
ENV_PREFIX="$ENV_ROOT/bioemu"

mkdir -p "$TARGET_DIR" "$ENV_ROOT"

echo "=== Installing BioEmu ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/microsoft/bioemu.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout 945ac453170f5d69057753d528fe5e58f104c29d
    cd -
fi

if [ -d "$ENV_PREFIX/conda-meta" ]; then
    echo "Conda environment already exists: $ENV_PREFIX"
else
    echo "Creating conda environment at $ENV_PREFIX..."
    conda create --prefix "$ENV_PREFIX" python=3.10 -y
fi
eval "$(conda shell.bash hook)"
conda activate "$ENV_PREFIX"

cd "$REPO_DIR"
pip install -e .
cd -

echo "=== BioEmu installation complete ==="
echo "Activate with: conda activate $ENV_PREFIX"
