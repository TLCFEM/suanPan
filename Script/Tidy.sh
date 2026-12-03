#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# Tidy.sh - Run clang-tidy over the project
#
# Configures a build directory to generate compile_commands.json and runs
# clang-tidy on all project sources in parallel. Third-party code is excluded.
# Warnings are treated as errors so that the script can be used as a CI gate.
#
# Usage: ./Tidy.sh [build_folder]
#   build_folder: Directory used for configuration, defaults to build-tidy
#
# Environment:
#   CLANG_TIDY: clang-tidy executable to use, defaults to clang-tidy
#   JOBS:       Number of parallel jobs, defaults to the number of processors
#
# Example: ./Tidy.sh ./build-tidy
# -----------------------------------------------------------------------------
set -uo pipefail

ROOT_DIR=$(dirname "$(dirname "$(realpath "$0")")")
BUILD_DIR=${1:-"$ROOT_DIR/build-tidy"}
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

# -Wno-error: the project compiles with -Werror, which turns diagnostics that
# clang does not know about into errors before clang-tidy can inspect the code.
# The remaining two flags silence GCC-only warnings that clang rejects.
printf '%s\0' "${FILES[@]}" |
  xargs -0 -r -n1 -P "$JOBS" "$CLANG_TIDY" -p "$BUILD_DIR" --quiet \
    --extra-arg=-Wno-error \
    --extra-arg=-Wno-unknown-warning-option \
    --extra-arg=-Wno-gnu-zero-variadic-macro-arguments \
    --warnings-as-errors='*'
