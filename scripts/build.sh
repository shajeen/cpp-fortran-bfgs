#!/usr/bin/env bash
set -euo pipefail

# ====================================================================
#  Build script for the C++ ↔ Fortran BFGS demo.
#
#  Usage:
#    ./scripts/build.sh                    # build and run (defaults)
#    ./scripts/build.sh 10 1e-8 5000       # 10-D, loose tol, many iters
#
#  Prerequisites (Ubuntu):
#    sudo apt install g++ gfortran cmake
#
#  Prerequisites (Fedora):
#    sudo dnf install gcc-c++ gcc-gfortran cmake
#
#  Prerequisites (Arch Linux):
#    sudo pacman -S gcc gcc-fortran cmake
# ====================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_DIR="${PROJECT_DIR}/build"

echo "=== Configuring build ==="
cmake -S "${PROJECT_DIR}" -B "${BUILD_DIR}" \
    -DCMAKE_BUILD_TYPE=Release

echo ""
echo "=== Compiling ==="
cmake --build "${BUILD_DIR}" -j "$(nproc)"

echo ""
echo "=== Build complete ==="
echo ""

# Run the demo, forwarding any extra args.
exec "${BUILD_DIR}/bfgs_demo" "$@"
