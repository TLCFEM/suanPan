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
# Downloads: HDF5, TBB, mimalloc, OpenBLAS, VTK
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
  DOWNLOAD_TOOL="wget"
elif command -v curl &>/dev/null; then
  DOWNLOAD_TOOL="curl"
else
  echo "Error: neither wget nor curl is installed. Please install one and try again."
  exit 1
fi

fetch_archive() {
  local DOWNLOAD_TO="$1"
  local DOWNLOAD_FROM="$2"

  if [ "$DOWNLOAD_TOOL" = "wget" ]; then
    wget -q -O "$DOWNLOAD_TO" "$DOWNLOAD_FROM"
  else
    curl -fsSL -o "$DOWNLOAD_TO" "$DOWNLOAD_FROM"
  fi
}

# Download and unpack one prebuild archive, then let the installer copy the
# files it needs into the repository. The temporary directory is removed
# afterwards.
install_prebuild() {
  local ARCHIVE="$1"
  local INSTALLER="$2"
  local TMP_DIR

  TMP_DIR="$(mktemp -d)"
  fetch_archive "$TMP_DIR/archive.tar.gz" "$PREBUILD_URL/$ARCHIVE.tar.gz"
  tar -xzf "$TMP_DIR/archive.tar.gz" -C "$TMP_DIR"
  "$INSTALLER" "$TMP_DIR"
  rm -rf "$TMP_DIR"
}

install_hdf5() {
  local TMP_DIR="$1"

  find "$TMP_DIR/lib" -name "*.a" -exec cp {} "$TARGET_DIR" \;

  rm -rf "${INCLUDE_DIR:?}/*" "$INCLUDE_DIR-$TOKEN/*"

  find "$TMP_DIR/include" -name "*.h" -exec cp {} "$INCLUDE_DIR" \;
}

install_tbb() {
  local TMP_DIR="$1"

  rm -rf "$TARGET_DIR/libtbb*"
  rm -rf "$TBB_INCLUDE_DIR/*"
  find "$TMP_DIR/tbb-install/lib" -name "lib*so*" -exec cp -P {} "$TARGET_DIR" \;
  cp -a "$TMP_DIR/tbb-install/include/." "$TBB_INCLUDE_DIR"
}

install_mimalloc() {
  local TMP_DIR="$1"

  find "$TMP_DIR/lib" -name "lib*so*" -exec cp -P {} "$TARGET_DIR" \;
}

install_openblas() {
  local TMP_DIR="$1"

  rm -rf "$TARGET_DIR/libopenblas*"
  cp "$TMP_DIR/libopenblas.a" "$TARGET_DIR"
}

install_vtk() {
  local TMP_DIR="$1"

  mkdir -p "$VTK_DIR"
  rm -f "$TMP_DIR/archive.tar.gz"
  cp -a "$TMP_DIR/." "$VTK_DIR"
}

RUNNER_IMAGE_NAME="$1"

if [[ "$RUNNER_IMAGE_NAME" == *"arm"* ]]; then
  TOKEN="linux-arm"
else
  TOKEN="linux"
fi

SCRIPT_DIR="$(dirname "$0")"
PREBUILD_URL="https://github.com/TLCFEM/prebuilds/releases/download/latest"
TARGET_DIR="$(realpath "$SCRIPT_DIR/../Libs/$TOKEN")"
INCLUDE_DIR="$SCRIPT_DIR/../Include/hdf"
TBB_INCLUDE_DIR="$SCRIPT_DIR/../Include/tbb"
VTK_DIR="$SCRIPT_DIR/../VTK"

if [ -d "$TARGET_DIR" ]; then
  find "$TARGET_DIR" -mindepth 1 ! -name "libflame.a" ! -name "libblis-mt.a" ! -name "libaoclutils.a" -delete
else
  mkdir -p "$TARGET_DIR"
fi

install_prebuild "HDF5-2.2.0-$RUNNER_IMAGE_NAME" install_hdf5
install_prebuild "tbb-v2023.2.0-$RUNNER_IMAGE_NAME" install_tbb
install_prebuild "mimalloc-$RUNNER_IMAGE_NAME" install_mimalloc
install_prebuild "OpenBLAS-0.3.34-$RUNNER_IMAGE_NAME-32" install_openblas
install_prebuild "VTK-9.7.2-$RUNNER_IMAGE_NAME" install_vtk

echo "Dependencies for $RUNNER_IMAGE_NAME have been downloaded and extracted to $TARGET_DIR."
