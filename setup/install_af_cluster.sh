#!/usr/bin/env bash
# Install AF_Cluster (Wayment-Steele et al., Nature 2023)
# Predicts multiple conformations via sequence clustering with AlphaFold2
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"
REPO_DIR="$TARGET_DIR/af_cluster"
ENV_PREFIX="$ENV_ROOT/af_cluster"
COLABFOLD_PREFIX="$ENV_ROOT/colabfold"

mkdir -p "$TARGET_DIR" "$ENV_ROOT"

echo "=== Installing AF_Cluster ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/HWaymentSteele/AF_Cluster.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout 6b22451c5a9def576f43824bb5573a9c1faf6c55
fi

if [ -d "$ENV_PREFIX/conda-meta" ]; then
    echo "Conda environment already exists: $ENV_PREFIX"
else
    echo "Creating conda environment at $ENV_PREFIX..."
    conda create --prefix "$ENV_PREFIX" python=3.10 -y
fi
eval "$(conda shell.bash hook)"
conda activate "$ENV_PREFIX"

pip install biopython matplotlib numpy pandas polyleven scikit-learn seaborn

echo "=== AF_Cluster installation complete ==="
echo "Activate with: conda activate $ENV_PREFIX"
echo "Clustering: python $REPO_DIR/scripts/ClusterMSA.py KEYWORD -i input.a3m -o output_dir"
echo "Prediction uses ColabFold at: $COLABFOLD_PREFIX"
echo "See setup/README.md; this script does not install ColabFold or its databases."
