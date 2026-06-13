#!/bin/bash
# Install all 5 benchmark method packages
set -e

TARGET_DIR="${1:-./packages}"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

echo "========================================="
echo "  AF_ClaSeq Benchmark — Install All"
echo "  Target: $TARGET_DIR"
echo "========================================="

mkdir -p "$TARGET_DIR"

bash "$SCRIPT_DIR/install_bioemu.sh" "$TARGET_DIR"
echo ""

bash "$SCRIPT_DIR/install_alphaflow.sh" "$TARGET_DIR"
echo ""

bash "$SCRIPT_DIR/install_cfold.sh" "$TARGET_DIR"
echo ""

bash "$SCRIPT_DIR/install_speach_af.sh" "$TARGET_DIR"
echo ""

bash "$SCRIPT_DIR/install_af_cluster.sh" "$TARGET_DIR"
echo ""

echo "========================================="
echo "  All packages installed to: $TARGET_DIR"
echo "========================================="
