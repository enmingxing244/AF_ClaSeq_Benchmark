#!/bin/bash
# Install BioEmu (Lewis et al., Science 2025)
# Pinned commit: 945ac453170f5d69057753d528fe5e58f104c29d
set -e

TARGET_DIR="${1:-./packages}"
REPO_DIR="$TARGET_DIR/bioemu"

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

echo "Creating conda environment 'bioemu'..."
conda create -n bioemu python=3.10 -y
eval "$(conda shell.bash hook)"
conda activate bioemu

cd "$REPO_DIR"
pip install -e .
cd -

echo "=== BioEmu installation complete ==="
echo "Activate with: conda activate bioemu"
