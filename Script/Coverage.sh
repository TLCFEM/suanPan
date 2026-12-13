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
# Coverage.sh - Run examples and collect timing data
#
# Executes example files with the compiled suanPan binary, records execution
# times, and generates a summary report. Creates a Results.tar.gz archive.
# Example, smoke-command, and test-suite failures are all reported and make
# the script exit with a nonzero status.
#
# Usage: ./Coverage.sh <build_folder> [--no-tests] [--concurrent-tests] [--mpi RANKS] [--timeout SECONDS]
#   build_folder:       Directory containing the compiled suanPan binary
#   --no-tests:         Skip the Catch2 test suite (useful for MPI builds)
#   --concurrent-tests: Run the Catch2 test suite alongside the examples
#   --mpi RANKS:        Launch every suanPan invocation through mpiexec/mpirun
#                       with RANKS processes, e.g. --mpi 2
#   --timeout SECONDS:  Kill an example after SECONDS (default: 300)
#
# Example: ./Coverage.sh ./build
#          ./Coverage.sh ./build --concurrent-tests
#          ./Coverage.sh ./build-mpi --no-tests --mpi 2
# -----------------------------------------------------------------------------
set -uo pipefail

# Passive waiting avoids OpenMP worker threads spinning while MPI ranks wait.
: "${OMP_WAIT_POLICY:=PASSIVE}"
export OMP_WAIT_POLICY

usage() {
  echo "Usage: $0 <build_folder> [--no-tests] [--concurrent-tests] [--mpi RANKS] [--timeout SECONDS]"
}

if [ $# -eq 0 ]; then
  usage
  exit 1
fi

BUILD_FOLDER=$1
shift

RUN_TESTS=1
CONCURRENT_TESTS=0
MPI_RANKS=0
EXAMPLE_TIMEOUT=300
while [ $# -gt 0 ]; do
  case "$1" in
  --no-tests) RUN_TESTS=0 ;;
  --concurrent-tests) CONCURRENT_TESTS=1 ;;
  --mpi)
    shift
    if [ $# -eq 0 ] || ! [[ "$1" =~ ^[1-9][0-9]*$ ]]; then
      echo "--mpi requires a positive number of ranks." >&2
      usage >&2
      exit 1
    fi
    MPI_RANKS=$1
    ;;
  --timeout)
    shift
    if [ $# -eq 0 ] || ! [[ "$1" =~ ^[1-9][0-9]*$ ]]; then
      echo "--timeout requires a positive number of seconds." >&2
      usage >&2
      exit 1
    fi
    EXAMPLE_TIMEOUT=$1
    ;;
  *)
    echo "Unknown option: $1" >&2
    usage >&2
    exit 1
    ;;
  esac
  shift
done

if [ "$RUN_TESTS" -eq 0 ] && [ "$CONCURRENT_TESTS" -eq 1 ]; then
  echo "--concurrent-tests cannot be used together with --no-tests." >&2
  usage >&2
  exit 1
fi

cd "$BUILD_FOLDER" || exit 1

if [ ! -f "suanPan" ]; then
  echo "This script must be executed in the folder contains suanPan."
  exit 1
fi

if [ ! -d "../Example" ]; then
  echo "This script must be executed in the sibling folder of Example folder."
  exit 1
fi

# GNU time is not installed everywhere. Prefer it when available, otherwise
# measure wall-clock time with nanosecond date output (or whole seconds).
find_time_binary() {
  local candidate
  for candidate in "$(type -P time 2>/dev/null)" /usr/bin/time /usr/local/bin/gtime /opt/homebrew/bin/gtime; do
    if [ -n "$candidate" ] && [ -x "$candidate" ] && "$candidate" -f '%e' /bin/true >/dev/null 2>&1; then
      echo "$candidate"
      return 0
    fi
  done
  return 1
}

TIME_BIN=$(find_time_binary) || TIME_BIN=""

TIMEOUT_CMD=()
if TIMEOUT_BIN=$(type -P timeout 2>/dev/null); then
  TIMEOUT_CMD=("$TIMEOUT_BIN" --signal=TERM --kill-after=5s "$EXAMPLE_TIMEOUT")
else
  echo "Cannot find timeout; examples run without a time limit." >&2
fi

# Example/Other/Example.supan is a benchmark that needs minutes even on one rank;
# it is not a correctness check and would dominate the timing summary.
mapfile -t files < <(find ../Example -name "*.supan" | grep -v "Misc" | grep -v "/Other/Example.supan")

declare -A timings

ROOTDIR=$(pwd)
TIME_TMP="$ROOTDIR/.coverage_time"
TEST_LOG="$ROOTDIR/Results/tests.log"
TEST_PID=""
mkdir -p Results
cleanup() {
  rm -f "$TIME_TMP"
  if [ -n "$TEST_PID" ]; then
    kill "$TEST_PID" 2>/dev/null || true
    wait "$TEST_PID" 2>/dev/null || true
  fi
}
trap cleanup EXIT

# Distributed builds need more than one rank to exercise the MPI code paths.
# The launcher is only used when explicitly requested with --mpi RANKS.
SUANPAN_CMD=("$ROOTDIR/suanPan")
if [ "$MPI_RANKS" -gt 0 ]; then
  MPIEXEC=$(type -P mpiexec || type -P mpirun || true)
  if [ -z "$MPIEXEC" ]; then
    echo "Cannot find mpiexec or mpirun for --mpi $MPI_RANKS." >&2
    exit 1
  fi
  SUANPAN_CMD=("$MPIEXEC" -n "$MPI_RANKS" "$ROOTDIR/suanPan")
  # Multiple ranks each starting a full set of BLAS/OpenMP threads oversubscribe
  # the machine and distort timings, so default to one thread per rank.
  if [ "$MPI_RANKS" -gt 1 ] && [ -z "${OMP_NUM_THREADS:-}" ]; then
    export OMP_NUM_THREADS=1
  fi
  echo "Running with $MPI_RANKS MPI ranks via $MPIEXEC (OMP_NUM_THREADS=${OMP_NUM_THREADS:-default})."
fi

LAST_STATUS=0
LAST_ELAPSED="n/a"

# Runs "$@" with its output sent to $1. Sets LAST_STATUS and LAST_ELAPSED.
run_timed() {
  local log_file=$1
  shift
  local start_ns start_sec end_ns end_sec

  if [ -n "$TIME_BIN" ]; then
    "$TIME_BIN" -f '%e' "$@" >"$log_file" 2>"$TIME_TMP"
    LAST_STATUS=$?
    LAST_ELAPSED=$(grep -E '^[0-9]+(\.[0-9]+)?$' "$TIME_TMP" | tail -n 1)
    [ -n "$LAST_ELAPSED" ] || LAST_ELAPSED=$(tail -n 1 "$TIME_TMP")
  else
    start_sec=$SECONDS
    start_ns=$(date +%s%N 2>/dev/null || echo 0)
    "$@" >"$log_file" 2>&1
    LAST_STATUS=$?
    end_ns=$(date +%s%N 2>/dev/null || echo 0)
    end_sec=$SECONDS
    if [[ "$start_ns" =~ ^[0-9]+$ && "$end_ns" =~ ^[0-9]+$ ]] && [ "$start_ns" -gt 0 ] && [ "$end_ns" -ge "$start_ns" ]; then
      LAST_ELAPSED=$(awk -v s="$start_ns" -v e="$end_ns" 'BEGIN { printf "%.2f", (e - s) / 1000000000 }')
    else
      LAST_ELAPSED=$((end_sec - start_sec))
    fi
  fi
}

# Starts the Catch2 suite in the background so it overlaps with the examples.
start_tests() {
  echo -e "\nRunning Catch2 test suite concurrently with examples (output saved to Results/tests.log) ..."
  "${SUANPAN_CMD[@]}" -ct >"$TEST_LOG" 2>&1 &
  TEST_PID=$!
}

# Collects the background test suite and reports its result.
wait_for_tests() {
  if wait "$TEST_PID"; then
    tail -n 3 "$TEST_LOG"
  else
    test_failures=1
    echo "Catch2 test suite failed; tail of Results/tests.log:" >&2
    tail -n 40 "$TEST_LOG" >&2
  fi
  TEST_PID=""
}

# Runs the Catch2 suite after the examples instead of alongside them.
run_tests_sequential() {
  echo -e "\nRunning Catch2 test suite (output saved to Results/tests.log) ..."
  if "${SUANPAN_CMD[@]}" -ct >"$TEST_LOG" 2>&1; then
    tail -n 3 "$TEST_LOG"
  else
    test_failures=1
    echo "Catch2 test suite failed; tail of Results/tests.log:" >&2
    tail -n 40 "$TEST_LOG" >&2
  fi
}

if [ "$RUN_TESTS" -eq 1 ] && [ "$CONCURRENT_TESTS" -eq 1 ]; then
  start_tests
fi

example_failures=0
for file in "${files[@]}"; do
  echo "Processing $file ..."

  FILEPATH=$(realpath "$file")
  FILEBASE=$(basename "$FILEPATH")

  cd "$(dirname "$FILEPATH")" || exit 1

  # Truncate rather than append so repeated runs do not duplicate output.
  run_timed "$ROOTDIR/Results/$FILEBASE" "${TIMEOUT_CMD[@]}" "${SUANPAN_CMD[@]}" -nc -f "$FILEBASE"

  if [ "$LAST_STATUS" -ne 0 ]; then
    echo "Error processing $file (exit code $LAST_STATUS)." >&2
    example_failures=$((example_failures + 1))
  fi

  cd "$ROOTDIR" || exit 1

  timings["$file"]="$LAST_ELAPSED"
done

echo -e "\n================================= Processing Time Summary ================================="
printf "%-80s %10s\n" "File" "Time (s)"
printf "%-80s %10s\n" "--------------------------------------------------------------------------------" "----------"

for file in "${files[@]}"; do
  printf "%-80s %10s\n" "$file" "${timings["$file"]}"
done

# These -t invocations exercise CLI parsing only (test_mode() is currently a
# no-op); the actual Catch2 suite is run via -ct below.
smoke_failures=0
for args in "-t" "-vb -t" "-nc -vb -t" "-nc -vb -np -t" "-v"; do
  # shellcheck disable=SC2086
  if ! "${TIMEOUT_CMD[@]}" "${SUANPAN_CMD[@]}" $args >/dev/null 2>&1; then
    echo "Smoke command failed: suanPan $args" >&2
    smoke_failures=$((smoke_failures + 1))
  fi
done

test_failures=0
if [ "$RUN_TESTS" -eq 1 ]; then
  if [ "$CONCURRENT_TESTS" -eq 1 ]; then
    wait_for_tests
  else
    run_tests_sequential
  fi

  rm -f "$TEST_LOG"
else
  echo -e "\nSkipping Catch2 test suite."
fi

if ! tar -czf Results.tar.gz Results; then
  echo "Failed to create Results.tar.gz." >&2
  exit 1
fi

if [ "$example_failures" -ne 0 ] || [ "$smoke_failures" -ne 0 ] || [ "$test_failures" -ne 0 ]; then
  echo "Coverage run finished with $example_failures failed example(s), $smoke_failures failed smoke command(s), and $test_failures failed test suite(s)." >&2
  exit 1
fi

echo "Coverage run completed successfully."
