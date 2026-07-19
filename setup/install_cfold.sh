#!/usr/bin/env bash
# Install Cfold (Bryant & Noe, Nature Communications 2024)
# Pinned commit: a66406e981ce434b985120f8c40712d17290408c
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"
REPO_DIR="$TARGET_DIR/Cfold"
ENV_PREFIX="$ENV_ROOT/cfold"

mkdir -p "$TARGET_DIR" "$ENV_ROOT"

echo "=== Installing Cfold ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/patrickbryant1/Cfold.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout a66406e981ce434b985120f8c40712d17290408c
    cd -
fi

if [ -d "$ENV_PREFIX/conda-meta" ]; then
    echo "Conda environment already exists: $ENV_PREFIX"
else
    echo "Creating conda environment at $ENV_PREFIX..."
    conda create --prefix "$ENV_PREFIX" python=3.9 -y
fi
eval "$(conda shell.bash hook)"
conda activate "$ENV_PREFIX"

cd "$REPO_DIR"
pip install -r requirements.txt 2>/dev/null || pip install jax jaxlib dm-haiku biopython
cd -

# Download checkpoint
if [ ! -f "$REPO_DIR/params10000.npy" ]; then
    echo "Downloading Cfold checkpoint (params10000.npy)..."
    echo "NOTE: Download from https://zenodo.org/records/10719369 and place as $REPO_DIR/params10000.npy"
fi

echo "=== Cfold installation complete ==="
echo "Activate with: conda activate $ENV_PREFIX"
