#!/bin/bash
# Install SPEACH_AF (Stein & Mchaourab, PLoS Comput Biol 2022)
# Pinned commit: 1287757bd7b67b4225071844ecb2e37e0b1c5cf7
set -e

TARGET_DIR="${1:-./packages}"
REPO_DIR="$TARGET_DIR/SPEACH_AF"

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

echo "Creating conda environment 'speach_af'..."
conda create -n speach_af python=3.9 -y
eval "$(conda shell.bash hook)"
conda activate speach_af

pip install biopython numpy

echo "SPEACH_AF also requires ColabFold for structure prediction."
echo "Install ColabFold separately: conda create -n colabfold && conda activate colabfold && pip install colabfold"

echo "=== SPEACH_AF installation complete ==="
echo "Activate with: conda activate speach_af"
