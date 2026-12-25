#!/usr/bin/env bash
# The C++ suite as CI runs it on Linux and macOS: ctest under both thread settings, then the CLI's
# MPI and thread identity test.  Usage: tools/ci_cpp_tests.sh <build directory>
# The library path for the prebuilt Boost (LD_LIBRARY_PATH, DYLD_LIBRARY_PATH) comes from the caller.
set -euo pipefail
build=$(cd "$1" && pwd)
repo=$(cd "$(dirname "$0")/.." && pwd)
jobs=$(nproc 2>/dev/null || sysctl -n hw.ncpu)

# Run the suite under BOTH thread settings.  BERTINI_NUM_THREADS is the thread count of every solve
# that does not choose its own (num_threads = 0; parallel::EffectiveThreadCount, ADR-0100), so the
# serial and threaded code paths genuinely differ; running both on every platform catches threading
# bugs (e.g. clone-per-thread) that a single setting would hide.  A suite that sets num_threads, or
# never solves, does the same work in both legs, so the serial leg runs only the suites labelled
# ambient_threads: those whose solves take their thread count from the variable (ADR-0106).
# `--parallel` is ctest's *process* parallelism (independent of the per-solve thread count); each
# top-level suite is its own ctest test, so a leg is as long as its slowest suite.
cd "$build"
echo "::group::ctest with BERTINI_NUM_THREADS unset (per-solve threading on)"
env -u BERTINI_NUM_THREADS ctest --output-on-failure --timeout 600 --parallel "$jobs"
echo "::endgroup::"
echo "::group::ctest -L ambient_threads with BERTINI_NUM_THREADS=1 (per-solve serial)"
BERTINI_NUM_THREADS=1 ctest --output-on-failure --timeout 600 --parallel "$jobs" -L ambient_threads
echo "::endgroup::"

# The published wheels ship WITHOUT MPI (we can't know the user's MPI), but this C++ build is
# MPI-enabled (the caller installed an MPI), so we verify the MPI runtime path actually works on
# each OS we support -- and, crucially, that it gives the SAME answer as the serial solve.  The
# blackbox CLI reads a file named `input` from the cwd and writes its results to `main_data`.
# mpirun -n 2 = one manager + one worker (the minimal pool).
#
# Run BOTH start-system families, because DistributeSystems broadcasts the start system to the
# workers and a dropped serialized member is invisible until that exact start system is sent.
# small.b2 (one affine group) infers total-degree; small_mhom.b2 (two groups) infers the
# multihomogeneous start system -- whose serialize() was once incomplete, crashing every worker.
#
# With a fixed randomseed, a path's result does not depend on the thread or rank that ran it
# (ADR-0071), so main_data must be BYTE-IDENTICAL across: serial, threaded without MPI, and MPI
# with one and with two threads per worker -- all set through BERTINI_NUM_THREADS.
cd "$build/core"
for case in small small_mhom; do
  { printf 'CONFIG\nrandomseed: 20261005;\n'; tail -n +2 "$repo/benchmark/inputs/${case}.b2"; } > input
  BERTINI_NUM_THREADS=1 ./bertini2 >/dev/null 2>&1; mv main_data serial
  BERTINI_NUM_THREADS=3 ./bertini2 >/dev/null 2>&1; mv main_data threaded
  BERTINI_NUM_THREADS=1 mpirun -n 2 --bind-to none ./bertini2 >/dev/null 2>&1; mv main_data mpi_1
  BERTINI_NUM_THREADS=2 mpirun -n 2 --bind-to none ./bertini2 >/dev/null 2>&1; mv main_data mpi_2
  echo "${case}: solution count $(head -n1 serial)"
  test -n "$(head -n1 serial)"
  for other in threaded mpi_1 mpi_2; do
    cmp serial "$other"   # identical, not merely the same count
    echo "  ${other}: identical to serial"
  done
  rm -f serial threaded mpi_1 mpi_2
done
