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
# CompileAll.sh - Compile all CMake build folders in parallel
#
# Discovers all cmake-build* and build/* folders and compiles them sequentially.
# Sources Intel oneAPI environment if available.
#
# Usage: ./CompileAll.sh
# -----------------------------------------------------------------------------
set -e

if [ -f "/opt/intel/oneapi/setvars.sh" ]; then
  source /opt/intel/oneapi/setvars.sh
fi

SCRIPT_DIR=$(realpath "$0")
SCRIPT_DIR=$(dirname "$SCRIPT_DIR")
SCRIPT_DIR=$(dirname "$SCRIPT_DIR")
cd "$SCRIPT_DIR" || exit

folders=()

while IFS= read -r -d '' folder; do
  folders+=("$folder")
done < <(find . -mindepth 1 -maxdepth 1 -type d -name "cmake-build*" -print0)

while IFS= read -r -d '' folder; do
  folders+=("$folder")
done < <([ -d ./build ] && find ./build -mindepth 1 -maxdepth 1 -type d ! -name '.*' -print0)

for folder in "${folders[@]}"; do
  (
    echo "Compiling $folder"
    cd "$folder" || exit
    cmake --build . --target all -j "$(nproc)"
  )
done
