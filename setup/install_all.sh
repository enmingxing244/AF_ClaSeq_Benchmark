#!/usr/bin/env bash
# Install the five automated upstream method checkouts and environments.
# ColabFold, CCTBX, and AlphaFold3 require the separate steps in setup/README.md.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
TARGET_DIR="${1:-$REPO_ROOT/packages}"
ENV_ROOT="${2:-$REPO_ROOT/envs}"

echo "========================================="
echo "  AF_ClaSeq Benchmark — Install All"
echo "  Target: $TARGET_DIR"
echo "  Environments: $ENV_ROOT"
echo "========================================="

mkdir -p "$TARGET_DIR"

bash "$SCRIPT_DIR/install_bioemu.sh" "$TARGET_DIR" "$ENV_ROOT"
echo ""

bash "$SCRIPT_DIR/install_alphaflow.sh" "$TARGET_DIR" "$ENV_ROOT"
echo ""

bash "$SCRIPT_DIR/install_cfold.sh" "$TARGET_DIR" "$ENV_ROOT"
echo ""

bash "$SCRIPT_DIR/install_speach_af.sh" "$TARGET_DIR" "$ENV_ROOT"
echo ""

bash "$SCRIPT_DIR/install_af_cluster.sh" "$TARGET_DIR" "$ENV_ROOT"
echo ""

echo "========================================="
echo "  All packages installed to: $TARGET_DIR"
echo "  Method environments installed to: $ENV_ROOT"
echo "  ColabFold, CCTBX, and AlphaFold3 are not installed by this command."
echo "  Follow setup/README.md before generating prediction or Rama-Z jobs."
echo "========================================="
