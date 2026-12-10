#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# linux-dependency.sh - Download Linux dependencies for CI/CD
#
# Downloads prebuilt library dependencies for Linux GitHub Actions runners
# and organizes them by architecture (x86_64 vs ARM).
#
# Usage: ./linux-dependency.sh <runner-image-name>
#   runner-image-name: GitHub Actions runner image (ubuntu-24.04, ubuntu-24.04-arm, etc.)
#
# Downloads: HDF5, TBB, mimalloc, AOCL (x86_64 only), OpenBLAS, VTK
# -----------------------------------------------------------------------------

set -e

if [ "$#" -ne 1 ]; then
  echo "Usage: $0 <runner-image-name>"
  exit 1
fi

if ! command -v tar &>/dev/null; then
  echo "Error: tar is not installed. Please install tar and try again."
  exit 1
fi

if command -v wget &>/dev/null; then
  DOWNLOADER="wget"
elif command -v curl &>/dev/null; then
  DOWNLOADER="curl"
else
  echo "Error: neither wget nor curl is installed. Please install one and try again."
  exit 1
fi

fetch_archive() {
  local OUTPUT_FILE="$1"
  local SOURCE_URL="$2"

  if [ "$DOWNLOADER" = "wget" ]; then
    wget -q -O "$OUTPUT_FILE" "$SOURCE_URL"
  else
    curl -fsSL -o "$OUTPUT_FILE" "$SOURCE_URL"
  fi
}

# Download and unpack one prebuild archive, then let the installer copy the
# files it needs into the repository. The extraction directory is removed
# afterwards.
install_prebuild() {
  local ARCHIVE_NAME="$1"
  local INSTALL_FUNC="$2"
  local EXTRACT_DIR

  EXTRACT_DIR="$(mktemp -d)"
  fetch_archive "$EXTRACT_DIR/archive.tar.gz" "$PREBUILD_BASE_URL/$ARCHIVE_NAME.tar.gz"
  tar -xzf "$EXTRACT_DIR/archive.tar.gz" -C "$EXTRACT_DIR"
  "$INSTALL_FUNC" "$EXTRACT_DIR"
  rm -rf "$EXTRACT_DIR"
}

install_hdf5() {
  local EXTRACT_DIR="$1"

  find "$EXTRACT_DIR/lib" -name "*.a" -exec cp {} "$LIB_DIR" \;

  rm -rf "${HDF5_INCLUDE_DIR:?}/*" "$HDF5_INCLUDE_DIR-$PLATFORM/*"

  find "$EXTRACT_DIR/include" -name "*.h" -exec cp {} "$HDF5_INCLUDE_DIR" \;
}

install_tbb() {
  local EXTRACT_DIR="$1"

  rm -rf "$LIB_DIR/libtbb*"
  rm -rf "${TBB_INCLUDE_DIR:?}/"*
  find "$EXTRACT_DIR/tbb-install/lib" -name "lib*so*" -exec cp -P {} "$LIB_DIR" \;
  cp -a "$EXTRACT_DIR/tbb-install/include/." "$TBB_INCLUDE_DIR"
}

install_mimalloc() {
  local EXTRACT_DIR="$1"

  find "$EXTRACT_DIR/lib" -name "lib*so*" -exec cp -P {} "$LIB_DIR" \;
}

install_aocl() {
  local EXTRACT_DIR="$1"

  cp "$EXTRACT_DIR/lib/libaocl.a" "$LIB_DIR"
}

install_openblas() {
  local EXTRACT_DIR="$1"

  rm -rf "$LIB_DIR/libopenblas*"
  cp "$EXTRACT_DIR/libopenblas.a" "$LIB_DIR"
}

install_vtk() {
  local EXTRACT_DIR="$1"

  mkdir -p "$VTK_INSTALL_DIR"
  rm -f "$EXTRACT_DIR/archive.tar.gz"
  cp -a "$EXTRACT_DIR/." "$VTK_INSTALL_DIR"
}

RUNNER_IMAGE="$1"

if [[ "$RUNNER_IMAGE" == *"arm"* ]]; then
  PLATFORM="linux-arm"
else
  PLATFORM="linux"
fi

SCRIPT_DIR="$(dirname "$0")"
PREBUILD_BASE_URL="https://github.com/TLCFEM/prebuilds/releases/download/latest"
LIB_DIR="$(realpath "$SCRIPT_DIR/../Libs/$PLATFORM")"
HDF5_INCLUDE_DIR="$SCRIPT_DIR/../Include/hdf"
TBB_INCLUDE_DIR="$SCRIPT_DIR/../Include/tbb"
VTK_INSTALL_DIR="$SCRIPT_DIR/../VTK"

if [ -d "$LIB_DIR" ]; then
  find "$LIB_DIR" -mindepth 1 ! -name "libflame.a" ! -name "libblis-mt.a" ! -name "libaoclutils.a" -delete
else
  mkdir -p "$LIB_DIR"
fi

install_prebuild "HDF5-2.2.0-$RUNNER_IMAGE" install_hdf5
install_prebuild "tbb-v2023.2.0-$RUNNER_IMAGE" install_tbb
install_prebuild "mimalloc-$RUNNER_IMAGE" install_mimalloc
if [[ "$RUNNER_IMAGE" != *"arm"* ]]; then
  install_prebuild "aocl-$RUNNER_IMAGE" install_aocl
fi
install_prebuild "OpenBLAS-0.3.34-$RUNNER_IMAGE-32" install_openblas
install_prebuild "VTK-9.7.2-$RUNNER_IMAGE" install_vtk

echo "Dependencies for $RUNNER_IMAGE have been downloaded and extracted to $LIB_DIR."
