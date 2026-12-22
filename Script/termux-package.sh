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
# termux-package.sh - Build a Termux package using termux-packages
#
# Clones termux-packages, injects the local source tree and recipe, runs the
# Termux package builder in Docker and copies the resulting DEB to build-termux.
#
# Usage: ./termux-package.sh [arch]
#
# Environment variables:
#   SUANPAN_TERMUX_BUILD_DIR  Output directory, defaults to $ROOT_DIR/build-termux
#   TERMUX_PACKAGES_DIR       termux-packages checkout path, defaults to
#                             $SUANPAN_TERMUX_BUILD_DIR/termux-packages
#   TERMUX_REPO               termux-packages repository URL
#   TERMUX_REPO_BRANCH        termux-packages branch, defaults to master
#   SUANPAN_TERMUX_CCACHE_DIR ccache directory, defaults to $ROOT_DIR/.ccache
# -----------------------------------------------------------------------------

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
ARCH="${1:-aarch64}"
BUILD_DIR="${SUANPAN_TERMUX_BUILD_DIR:-$ROOT_DIR/build-termux}"
PACKAGES_DIR="${TERMUX_PACKAGES_DIR:-$BUILD_DIR/termux-packages}"
REPO_URL="${TERMUX_REPO:-https://github.com/termux/termux-packages.git}"
REPO_BRANCH="${TERMUX_REPO_BRANCH:-master}"
RECIPE_DIR="$ROOT_DIR/Termux/suanpan"
CCACHE_HOST_DIR="${SUANPAN_TERMUX_CCACHE_DIR:-$ROOT_DIR/.ccache}"
CCACHE_HOST_BIN="$(type -P ccache || true)"
CCACHE_TOOL_DIR="$BUILD_DIR/ccache-tool"

if ! command -v docker >/dev/null 2>&1; then
  echo "Error: Docker is required to run the Termux package builder." >&2
  exit 1
fi

if [ ! -d "$RECIPE_DIR" ]; then
  echo "Error: Termux package recipe was not found at $RECIPE_DIR." >&2
  exit 1
fi

if [ ! -d "$PACKAGES_DIR/.git" ]; then
  mkdir -p "$(dirname "$PACKAGES_DIR")"
  git clone --depth 1 --branch "$REPO_BRANCH" "$REPO_URL" "$PACKAGES_DIR"
fi

rm -rf "$PACKAGES_DIR/packages/suanpan"
cp -R "$RECIPE_DIR" "$PACKAGES_DIR/packages/suanpan"
sed -i 's|^TERMUX_PKG_SRCURL=.*|TERMUX_PKG_SRCURL="git+file:///home/builder/termux-packages/suanPan-src"|' "$PACKAGES_DIR/packages/suanpan/build.sh"

rm -rf "$PACKAGES_DIR/suanPan-src"
git clone --quiet --local "$ROOT_DIR" "$PACKAGES_DIR/suanPan-src"
git -C "$PACKAGES_DIR/suanPan-src" checkout --quiet -B termux-package-build

rm -rf "$PACKAGES_DIR/output"

mkdir -p "$CCACHE_HOST_DIR"
TERMUX_DOCKER_RUN_EXTRA_ARGS="--volume $CCACHE_HOST_DIR:/home/builder/.ccache ${TERMUX_DOCKER_RUN_EXTRA_ARGS:-}"
TERMUX_DOCKER_EXEC_EXTRA_ARGS="--env CCACHE_DIR=/home/builder/.ccache --env CCACHE_MAXSIZE=3G --env CCACHE_COMPRESS=true ${TERMUX_DOCKER_EXEC_EXTRA_ARGS:-}"
if [ -n "$CCACHE_HOST_BIN" ]; then
  mkdir -p "$CCACHE_TOOL_DIR"
  install -m 0755 "$CCACHE_HOST_BIN" "$CCACHE_TOOL_DIR/ccache"
  TERMUX_DOCKER_RUN_EXTRA_ARGS+=" --volume $CCACHE_TOOL_DIR:/home/builder/.ccache-tool:ro"
  TERMUX_DOCKER_EXEC_EXTRA_ARGS+=" --env SUANPAN_CCACHE_BIN=/home/builder/.ccache-tool/ccache"
else
  echo "Warning: ccache not found on host, building without compiler cache." >&2
fi
export TERMUX_DOCKER_RUN_EXTRA_ARGS TERMUX_DOCKER_EXEC_EXTRA_ARGS

echo "Building Termux package for $ARCH..."
(
  cd "$PACKAGES_DIR"
  ./scripts/run-docker.sh ./build-package.sh -I -a "$ARCH" suanpan
)

mkdir -p "$BUILD_DIR"
find "$PACKAGES_DIR/output" -maxdepth 1 -type f -name '*.deb' -exec mv -f {} "$BUILD_DIR/" \;

echo "Termux package built successfully:"
find "$BUILD_DIR" -maxdepth 1 -type f -name '*.deb' -print
