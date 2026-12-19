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
# CMake and builds the command line executable with TBB based parallelism.
#
# Usage: ./termux-build.sh [branch]
#
# Environment variables:
#   SUANPAN_REPO       Git repository URL
#   SUANPAN_BRANCH     Branch to build when no argument is given
#   SUANPAN_SRC_DIR    Source directory, defaults to $HOME/suanPan
#   SUANPAN_BUILD_DIR  Build directory, defaults to $SUANPAN_SRC_DIR/build-termux
#   SUANPAN_JOBS       Number of parallel build jobs, defaults to nproc
#   SUANPAN_PACKAGE    Build a DEB package when set to ON or DEB
# -----------------------------------------------------------------------------

set -euo pipefail

REPO_URL="${SUANPAN_REPO:-https://github.com/TLCFEM/suanPan.git}"
BRANCH="${1:-${SUANPAN_BRANCH:-dev}}"
SRC_DIR="${SUANPAN_SRC_DIR:-$HOME/suanPan}"
BUILD_DIR="${SUANPAN_BUILD_DIR:-$SRC_DIR/build-termux}"
JOBS="${SUANPAN_JOBS:-$(nproc)}"
PACKAGE="${SUANPAN_PACKAGE:-OFF}"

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
pkg install -y libc++ clang flang cmake ninja git dpkg libhdf5 libopenblas libtbb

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

FLANG_PATH="$PREFIX/bin/flang"
if [ ! -x "$FLANG_PATH" ]; then
  echo "Error: Flang was not found at $FLANG_PATH." >&2
  exit 1
fi

# The bundled linux-arm libraries are built for glibc and conflict with the
# Android libraries provided by Termux.
rm -rf "${SRC_DIR:?}/Libs/linux-arm"

# Pass the compiler explicitly. This also recovers from a previous failed
# configure that cached CMAKE_Fortran_COMPILER as NOTFOUND, which otherwise
# makes CMake skip the compiler search and fail with a missing Fortran error.
# Clear linker flags cached by older versions of this script; the project now
# links Android's liblog itself.
CMAKE_ARGS=(
  -DCMAKE_BUILD_TYPE=Release
  -DCMAKE_Fortran_COMPILER="$FLANG_PATH"
  -DCMAKE_EXE_LINKER_FLAGS=
  -DCMAKE_INSTALL_PREFIX="$PREFIX"
  -DSP_BUILD_PARALLEL=ON
  -DSP_ENABLE_AVX2=OFF
  -DSP_ENABLE_HDF5=ON
  -DSP_ENABLE_SYSLIB=ON
  -DSP_OPENBLAS_PATH="$OPENBLAS_PATH"
  -DHDF5_ROOT="$PREFIX"
)

if [ "$PACKAGE" = "ON" ] || [ "$PACKAGE" = "DEB" ]; then
  CMAKE_ARGS+=(-DBUILD_PACKAGE=DEB)
fi

echo "Configuring suanPan..."
cmake -S "$SRC_DIR" -B "$BUILD_DIR" -G Ninja "${CMAKE_ARGS[@]}"

echo "Building suanPan..."
cmake --build "$BUILD_DIR" --target suanPan --parallel "$JOBS"

if [ "$PACKAGE" = "ON" ] || [ "$PACKAGE" = "DEB" ]; then
  echo "Packaging suanPan..."
  cmake --build "$BUILD_DIR" --target package --parallel "$JOBS"
  echo
  echo "suanPan package built successfully:"
  find "$BUILD_DIR" -maxdepth 1 -name '*.deb' -print
else
  echo
  echo "suanPan built successfully: $BUILD_DIR/suanPan"
fi
echo "Run it with:"
echo "  $BUILD_DIR/suanPan -nc -f $SRC_DIR/Example/Other/MPC.supan"
