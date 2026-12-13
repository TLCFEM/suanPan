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
# mac-patcher.sh - macOS dylib bundler and patcher
#
# Bundles all required non-system dylibs for binaries and existing dylibs,
# then patches them to use relative paths for portability.
#
# Usage: ./mac-patcher.sh [directory]
#   directory: Optional target directory (defaults to current)
#
# Example:
#   ./mac-patcher.sh
#   ./mac-patcher.sh /path/to/appdir
# -----------------------------------------------------------------------------

set -e

if [ $# -gt 0 ]; then
  pushd "$1" >/dev/null
fi

BIN_DIR="bin"
LIB_DIR="lib"

echo "Bundling all required dylibs for binaries and existing dylibs..."

copy_deps() {
  local target="$1"
  local hostdir=$(dirname "$target")
  otool -L "$target" | tail -n +2 | awk '{print $1}' | while read -r dep; do
    [[ "$dep" == /usr/lib/* || "$dep" == /System/* || "$dep" == "$target" ]] && continue
    depname=$(basename "$dep")
    if [[ "$dep" == @rpath/* ]]; then
      abspath="$hostdir/${dep#@rpath/}"
    else
      abspath="$dep"
    fi
    if [[ -f "$abspath" && ! -f "$LIB_DIR/$depname" ]]; then
      echo "Copying $abspath to $LIB_DIR/"
      cp "$abspath" "$LIB_DIR/"
      copy_deps "$abspath"
      touch "$LIB_DIR/.new_dylib_copied"
    fi
  done
}

while :; do
  rm -f "$LIB_DIR/.new_dylib_copied"

  for target in "$BIN_DIR"/* "$LIB_DIR"/*.dylib; do
    [[ -f "$target" ]] && file "$target" | grep -q 'Mach-O' && copy_deps "$target"
  done

  [ -f "$LIB_DIR/.new_dylib_copied" ] || break
done

for target in "$BIN_DIR"/*; do
  if ! [[ -f "$target" ]] || ! file "$target" | grep -q 'Mach-O'; then
    continue
  fi
  echo "Patching $target"
  otool -L "$target" | tail -n +2 | awk '{print $1}' | while read -r dep; do
    [[ "$dep" == /usr/lib/* || "$dep" == /System/* ]] && continue
    install_name_tool -change "$dep" "@executable_path/../lib/$(basename "$dep")" "$target"
  done
done

for target in "$LIB_DIR"/*.dylib; do
  if [[ ! -f "$target" ]] || ! file "$target" | grep -q 'Mach-O'; then
    continue
  fi
  echo "Patching $target"
  install_name_tool -id "@loader_path/$(basename "$target")" "$target"
  otool -L "$target" | tail -n +2 | awk '{print $1}' | while read -r dep; do
    [[ "$dep" == /usr/lib/* || "$dep" == /System/* ]] && continue
    depname=$(basename "$dep")
    if [[ -f "$LIB_DIR/$depname" ]]; then
      install_name_tool -change "$dep" "@loader_path/$depname" "$target"
    fi
  done
done

echo "Verification:"

for target in "$BIN_DIR"/* "$LIB_DIR"/*.dylib; do
  if [[ ! -f "$target" ]] || ! file "$target" | grep -q 'Mach-O'; then
    continue
  fi
  echo "== $target =="
  otool -L "$target"
done

if [ $# -gt 0 ]; then
  popd >/dev/null
fi

echo "Done!"
