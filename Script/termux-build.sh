#!/usr/bin/env bash
#  Copyright (C) 2017-2027 Theodore Chang
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#  You should have received a copy of the GNU General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

# -----------------------------------------------------------------------------
# termux-build.sh - Download and build suanPan inside Termux
#
# Installs the required Termux packages, clones suanPan, configures it with
# CMake and builds the command line executable.
#
# Usage: ./termux-build.sh [branch]
#
# Environment variables:
#   SUANPAN_REPO       Git repository URL
#   SUANPAN_BRANCH     Branch to build when no argument is given
#   SUANPAN_SRC_DIR    Source directory, defaults to $HOME/suanPan
#   SUANPAN_BUILD_DIR  Build directory, defaults to $SUANPAN_SRC_DIR/build-termux
#   SUANPAN_JOBS       Number of parallel build jobs, defaults to nproc
# -----------------------------------------------------------------------------

set -euo pipefail

REPO_URL="${SUANPAN_REPO:-https://github.com/TLCFEM/suanPan.git}"
BRANCH="${1:-${SUANPAN_BRANCH:-dev}}"
SRC_DIR="${SUANPAN_SRC_DIR:-$HOME/suanPan}"
BUILD_DIR="${SUANPAN_BUILD_DIR:-$SRC_DIR/build-termux}"
JOBS="${SUANPAN_JOBS:-$(nproc)}"

if [ -z "${PREFIX:-}" ] || [ ! -d "$PREFIX" ]; then
  echo "Error: this script must be run inside Termux." >&2
  exit 1
fi

if [ "$(id -u)" -eq 0 ]; then
  echo "Error: do not run this script as root; Termux packages cannot be installed as root." >&2
  exit 1
fi

echo "Installing build dependencies..."
pkg update -y
pkg install -y clang cmake flang git libhdf5 libopenblas ninja

if [ -d "$SRC_DIR/.git" ]; then
  echo "Using existing repository at $SRC_DIR."
  echo "Delete that directory first if you want a fresh download."
elif [ -e "$SRC_DIR" ]; then
  echo "Error: $SRC_DIR exists but is not a Git repository." >&2
  exit 1
else
  echo "Cloning $REPO_URL ($BRANCH)..."
  git clone --depth 1 --branch "$BRANCH" "$REPO_URL" "$SRC_DIR"
fi

OPENBLAS_PATH="$PREFIX/lib/libopenblas.so"
if [ ! -e "$OPENBLAS_PATH" ]; then
  echo "Error: OpenBLAS was not found at $OPENBLAS_PATH." >&2
  exit 1
fi

# Catch2 uses Android's liblog when built for Android. Termux normally resolves
# it from /system/lib64; the Termux Docker image keeps it under opt/aosp.
LINKER_FLAGS="-llog"
for LOG_DIR in "$PREFIX/opt/aosp/lib64" "$PREFIX/opt/aosp/lib" /system/lib64 /system/lib; do
  if [ -e "$LOG_DIR/liblog.so" ]; then
    LINKER_FLAGS="-L$LOG_DIR -llog"
    break
  fi
done

echo "Configuring suanPan..."
cmake -S "$SRC_DIR" -B "$BUILD_DIR" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DSP_ENABLE_AVX2=OFF \
  -DSP_ENABLE_HDF5=ON \
  -DSP_ENABLE_SYSLIB=ON \
  -DSP_OPENBLAS_PATH="$OPENBLAS_PATH" \
  -DHDF5_ROOT="$PREFIX" \
  -DCMAKE_EXE_LINKER_FLAGS="$LINKER_FLAGS"

echo "Building suanPan..."
cmake --build "$BUILD_DIR" --target suanPan --parallel "$JOBS"

echo
echo "suanPan built successfully: $BUILD_DIR/suanPan"
echo "Run it with:"
echo "  $BUILD_DIR/suanPan -nc -f $SRC_DIR/Example/Other/MPC.supan"
