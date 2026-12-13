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
# linux-patcher.sh - Linux shared library bundler
#
# Bundles non-system shared library dependencies and patches binaries to use
# relative runtime paths for portability.
#
# Usage: ./linux-patcher.sh <target_binary>
#
# Example:
#   ./linux-patcher.sh ./bin/suanPan
# -----------------------------------------------------------------------------

set -e

if [ $# -ne 1 ]; then
  echo "Usage: $0 <target_binary>"
  exit 1
fi

for TOOL in ldd awk realpath patchelf; do
  if ! command -v "$TOOL" >/dev/null 2>&1; then
    echo "Error: Required tool '$TOOL' is not installed or not in PATH."
    exit 1
  fi
done

TARGET="$1"
LIBDIR="$(realpath "$(dirname "$TARGET")/../lib")"

mkdir -p "$LIBDIR"

echo "Scanning $TARGET ..."

ldd "$TARGET" | awk '/=>/ { print $3 }' | while read -r DEPENDENCY; do
  if [ -z "$DEPENDENCY" ] || [ ! -f "$DEPENDENCY" ]; then continue; fi
  FILENAME=$(basename "$DEPENDENCY")
  case "$FILENAME" in
  libgcc_s* | libgfortran* | libgomp* | libm* | libquadmath* | libstdc++*) ;;
  *) continue ;;
  esac
  DEST="$LIBDIR/$FILENAME"
  if [ ! -f "$DEST" ]; then
    echo "Copying $FILENAME to $LIBDIR"
    cp "$DEPENDENCY" "$DEST"
  fi
done

echo "Patching $TARGET ..."

patchelf --set-rpath "$ORIGIN/../lib" "$TARGET"

for DEPENDENCY in "$LIBDIR"/*.so*; do
  if [ -f "$DEPENDENCY" ]; then
    echo "Patching $DEPENDENCY ..."
    patchelf --set-rpath "$ORIGIN" "$DEPENDENCY"
  fi
done

echo "Done."
