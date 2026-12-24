# ADR-0080: Intel macOS is retired from CI and from the wheels

**Status:** Accepted
**Date:** 2026-12-21

## Context

Intel macOS had been dropped once before (a SIGABRT in pytest seen only on Intel runners, never reproduced), and was brought back on trial (#215) after the eigenpy-boundary faults of ADR-0006 were fixed, so that people on older Macs could install b2.

On 2026-12-21 the Intel jobs became untenable, for a reason outside b2:

- Homebrew no longer bottles the current formulae for Intel macOS.  The `macos-15-intel` C++ test job's `brew install gmp mpfr libmpc eigen@3 open-mpi ccache` upgraded cmake to 4.5.1 and compiled it from source (18 minutes), then began compiling gcc 16.2 (open-mpi depends on it), and the step was killed at its 60-minute timeout.
- The Intel wheel jobs had no prebuilt dependency bundle at all: every run compiled Boost and eigenpy from source.  With no `timeout-minutes`, five of them held all of the repository's concurrent macOS runners for hours, so the arm64 macOS jobs of other pull requests (#554) waited without a runner.
- The Intel wheels require macOS 15 anyway (a wheel's deployment target follows the runner, because the bundled Homebrew libraries are built for it), so they reached only the newest Intel Macs, not the older machines they were meant for.

b2 does not compile its dependencies from source in CI: silviana, "compiling everything from source for what doesn't come from homebrew is unacceptable to me", and "homebrew not providing for intel is the killer".

## Decision

Intel macOS is not built or tested.  `macos-15-intel` leaves the build matrix of `build_and_test.yml`, the `macos-intel` choice of its manual `os` input, and the target list of `build-macos-deps.yml`.  macOS means arm64 on `macos-15`.  Wheels released earlier (up to 4.0.x) stay on PyPI.

## Consequences

- Do not put `macos-15-intel` (or another Intel macOS runner) back into the matrix with dependencies from Homebrew: it compiles them from source and starves the other macOS jobs of runners.
- A way back that compiles nothing would take the Intel libraries from conda-forge's osx-64 builds (prebuilt, and built for an older macOS than Homebrew's), with a prebuilt bundle like arm64's; that is its own project, with its own decision record.
- The README already lists Intel macOS as not supported; the 5.0.0 changelog records the removal.
- The workflow still names both Homebrew prefixes (`/opt/homebrew`, `/usr/local`); the missing one is skipped, so that needs no change.
