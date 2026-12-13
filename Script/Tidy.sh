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
# Tidy.sh - Run clang-tidy over the project or over changed files
#
# Configures a build directory to generate compile_commands.json and runs
# clang-tidy in parallel. Third-party code is excluded. When a base revision is
# given, only source files changed relative to that revision are checked.
# Warnings are treated as errors so that the script can be used as a CI gate.
#
# Usage: ./Tidy.sh [--base <ref>] [build_folder]
#   --base <ref>: Git revision to compare against, using the merge base between
#                 <ref> and HEAD. Only changed source files are processed.
#                 Without it, all project sources are checked.
#   build_folder: Directory used for configuration, defaults to build-tidy
#
# Environment:
#   CLANG_TIDY: clang-tidy executable to use, defaults to clang-tidy
#   JOBS:       Number of parallel jobs, defaults to the number of processors
#
# Example: ./Tidy.sh --base origin/dev ./build-tidy
# -----------------------------------------------------------------------------
set -uo pipefail

ROOT_DIR=$(dirname "$(dirname "$(realpath "$0")")")
BUILD_DIR="$ROOT_DIR/build-tidy"
BASE_REF=

usage() {
  sed -n '3,20p' "$0" | sed 's/^# \{0,1\}//'
}

while [ $# -gt 0 ]; do
  case "$1" in
    --base)
      if [ $# -lt 2 ]; then
        echo "Error: --base requires a revision." >&2
        exit 1
      fi
      BASE_REF=$2
      shift 2
      ;;
    -h | --help)
      usage
      exit 0
      ;;
    -*)
      echo "Error: unknown option '$1'." >&2
      usage >&2
      exit 1
      ;;
    *)
      BUILD_DIR=$1
      shift
      ;;
  esac
done

CLANG_TIDY=${CLANG_TIDY:-clang-tidy}
JOBS=${JOBS:-$(nproc)}

if [ ! -f "$BUILD_DIR/compile_commands.json" ]; then
  cmake -S "$ROOT_DIR" -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release || exit 1
fi

mapfile -t FILES < <(
  grep -o '"file": *"[^"]*"' "$BUILD_DIR/compile_commands.json" |
    sed 's/.*"\(.*\)"/\1/' |
    grep -E '\.(c|cc|cpp|cxx)$' |
    grep -v '/Include/' |
    grep -v '/Toolbox/superlu' |
    sort -u
)

if [ ${#FILES[@]} -eq 0 ]; then
  echo "Error: no source files found in $BUILD_DIR/compile_commands.json." >&2
  exit 1
fi

resolve_path() {
  case "$1" in
    /*) realpath -m "$1" ;;
    *) realpath -m "$ROOT_DIR/$1" ;;
  esac
}

if [ -n "$BASE_REF" ]; then
  if git -C "$ROOT_DIR" rev-parse --verify --quiet "${BASE_REF}^{commit}" >/dev/null 2>&1; then
    DIFF_ARGS=("${BASE_REF}...HEAD")
  elif git -C "$ROOT_DIR" rev-parse --verify --quiet "${BASE_REF}^{tree}" >/dev/null 2>&1; then
    # Allow an empty tree to lint the root commit.
    DIFF_ARGS=("$BASE_REF" HEAD)
  else
    echo "Error: '$BASE_REF' is not a valid Git revision." >&2
    exit 1
  fi

  mapfile -t CHANGED < <(git -C "$ROOT_DIR" diff --name-only --diff-filter=ACMR "${DIFF_ARGS[@]}")
  if [ ${#CHANGED[@]} -eq 0 ]; then
    echo "No files changed relative to '$BASE_REF'; nothing to check."
    exit 0
  fi

  declare -A CHANGED_SET=()
  for FILE in "${CHANGED[@]}"; do
    CHANGED_SET["$(resolve_path "$FILE")"]=1
  done

  SELECTED=()
  for FILE in "${FILES[@]}"; do
    if [[ -n "${CHANGED_SET["$(resolve_path "$FILE")"]+x}" ]]; then
      SELECTED+=("$FILE")
    fi
  done
  FILES=("${SELECTED[@]}")

  if [ ${#FILES[@]} -eq 0 ]; then
    echo "No changed source files to check relative to '$BASE_REF'."
    exit 0
  fi
fi

# -Wno-error: the project compiles with -Werror, which turns diagnostics that
# clang does not know about into errors before clang-tidy can inspect the code.
# The remaining two flags silence GCC-only warnings that clang rejects.
printf '%s\0' "${FILES[@]}" |
  xargs -0 -r -n1 -P "$JOBS" "$CLANG_TIDY" -p "$BUILD_DIR" --quiet \
    --extra-arg=-Wno-error \
    --extra-arg=-Wno-unknown-warning-option \
    --extra-arg=-Wno-gnu-zero-variadic-macro-arguments \
    --warnings-as-errors='*'
