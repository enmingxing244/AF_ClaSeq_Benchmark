#!/bin/bash
# Install AF_Cluster (Wayment-Steele et al., Nature 2023)
# Predicts multiple conformations via sequence clustering with AlphaFold2
set -e

TARGET_DIR="${1:-./packages}"
REPO_DIR="$TARGET_DIR/af_cluster"

echo "=== Installing AF_Cluster ==="
echo "Target: $REPO_DIR"

if [ -d "$REPO_DIR" ]; then
    echo "Directory $REPO_DIR already exists. Skipping clone."
else
    git clone https://github.com/HWaymentSteele/AF_Cluster.git "$REPO_DIR"
    cd "$REPO_DIR"
    git checkout 6b22451c5a9def576f43824bb5573a9c1faf6c55
fi

echo "Creating conda environment 'af_cluster'..."
conda create -n af_cluster python=3.10 -y
eval "$(conda shell.bash hook)"
conda activate af_cluster

pip install biopython matplotlib numpy pandas polyleven scikit-learn seaborn

echo "=== AF_Cluster installation complete ==="
echo "Activate with: conda activate af_cluster"
echo "Clustering: python $REPO_DIR/scripts/ClusterMSA.py KEYWORD -i input.a3m -o output_dir"
echo "Prediction uses ColabFold (colabfold_batch) on the clustered sub-MSAs"
