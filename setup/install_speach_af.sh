#!/usr/bin/env bash
# Install SPEACH_AF (Stein & Mchaourab, PLoS Comput Biol 2022)
# Pinned commit: 1287757bd7b67b4225071844ecb2e37e0b1c5cf7
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"
REPO_DIR="$TARGET_DIR/SPEACH_AF"
ENV_PREFIX="$ENV_ROOT/speach_af"
COLABFOLD_PREFIX="$ENV_ROOT/colabfold"

mkdir -p "$TARGET_DIR" "$ENV_ROOT"

echo "=== Installing SPEACH_AF ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/RSvan/SPEACH_AF.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout 1287757bd7b67b4225071844ecb2e37e0b1c5cf7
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

pip install biopython numpy

echo "SPEACH_AF also requires ColabFold for structure prediction."
echo "Install and validate ColabFold separately at: $COLABFOLD_PREFIX"
echo "See setup/README.md; this script does not install ColabFold or its databases."

echo "=== SPEACH_AF installation complete ==="
echo "Activate with: conda activate $ENV_PREFIX"
