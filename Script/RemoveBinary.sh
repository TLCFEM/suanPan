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
# RemoveBinary.sh - Remove compiled binaries from build folders
#
# Removes suanPan binaries from cmake-build* and build* directories
# relative to the script location.
#
# Usage: ./RemoveBinary.sh
# -----------------------------------------------------------------------------

set -e

shopt -s nullglob

SCRIPT_DIR=$(realpath "$0")
SCRIPT_DIR=$(dirname "$SCRIPT_DIR")
SCRIPT_DIR=$(dirname "$SCRIPT_DIR")
cd "$SCRIPT_DIR" || exit

path_array=(cmake-build*)
path_array+=(build*)

for path in "${path_array[@]}"; do
  path_file="${path}/suanPan"
  if [ -f "$path_file" ]; then
    rm "$path_file"
  fi
done

echo "Successfully removed all compiled binaries in following folders."
echo "${path_array[@]}"
