#!/usr/bin/env bash
# Install AlphaFlow (Jing et al., ICML 2024)
# Pinned commit: 0408d7c89dac444a43a9089d7427ce470b0a5e67
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"
REPO_DIR="$TARGET_DIR/alphaflow"
ENV_PREFIX="$ENV_ROOT/alphaflow"

mkdir -p "$TARGET_DIR" "$ENV_ROOT"

echo "=== Installing AlphaFlow ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/bjing2016/alphaflow.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout 0408d7c89dac444a43a9089d7427ce470b0a5e67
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
pip install -e .
cd -

# Download model weights
echo "Downloading AlphaFlow weights..."
mkdir -p "$REPO_DIR/weights"
cd "$REPO_DIR/weights"

# PDB base model (recommended for full diversity)
if [ ! -f "alphaflow_pdb_base_202402.pt" ]; then
    echo "Downloading PDB base model..."
    wget -q https://huggingface.co/bjing2016/alphaflow/resolve/main/alphaflow_pdb_base_202402.pt
fi

# PDB distilled model (faster, single-pass)
if [ ! -f "alphaflow_pdb_distilled_202402.pt" ]; then
    echo "Downloading PDB distilled model..."
    wget -q https://huggingface.co/bjing2016/alphaflow/resolve/main/alphaflow_pdb_distilled_202402.pt
fi

cd -

echo "=== AlphaFlow installation complete ==="
echo "Activate with: conda activate $ENV_PREFIX"
echo "Weights: $REPO_DIR/weights/"
