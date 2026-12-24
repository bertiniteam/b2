# ADR-0083: macOS wheels are tested in the job that built them

**Status:** Accepted; amended by ADR-0097 (macOS C++ tests in the 3.14 wheel job)
**Date:** 2026-12-22

## Context

Each macOS wheel was built in one job and tested in another, `test_wheels_linux_macos`, which downloaded the wheel onto a fresh `macos-15` runner, installed it and ran the full pytest suite.  A full run (a merge to `develop`) therefore asked GitHub for eleven macOS runners: the C++ tests, five wheel builds (Python 3.10 to 3.14) and five wheel tests.

macOS arm64 runners are the scarce ones.  On 2026-12-21 and 22 GitHub cancelled queued macOS jobs on `develop` four times, with the annotation "The job was not acquired by Runner of type hosted even after multiple attempts ... Due to capacity constraints, jobs targeting macOS arm64 runners may experience longer queue times."  Each time the run failed with every test passed, and took a rerun of the cancelled jobs to complete; one merge needed three.  ADR-0081 already cut a pull request to one macOS wheel; a merge still asked for eleven runners, and every request was another chance to be starved.

The separate test job came from a general split of the workflow in May 2026 (ec1c14842), not from a recorded decision.  What it did prove is that the wheel works on a machine without the build's libraries: the build runner has Homebrew's GMP, MPFR and MPC and the prebuilt Boost and eigenpy in `/tmp/deps-py`, and `CIBW_ENVIRONMENT_MACOS` points `DYLD_FALLBACK_LIBRARY_PATH` at them, so on that runner an import can succeed through a library `delocate` did not bundle.  silviana: "a fresh install ... i am not sure it's ever saved me.  so i think i can let it go, so that i get better CI."

## Decision

The macOS wheels are tested by cibuildwheel in `build_macos_ubuntu_wheels`, on the runner that built them, as the Linux wheels already were (in their container):

- `CIBW_TEST_COMMAND_MACOS` runs `tools/check_macos_wheel_bundles.py`, then the full pytest suite, as the separate job did.
- `CIBW_BEFORE_TEST_MACOS` installs `open-mpi`, so `mpi4py` builds and the MPI test modules run at one rank (zero skips, as before).  cibuildwheel runs it after the wheel is built and repaired, so it cannot change what the wheel bundles.
- `CIBW_TEST_REQUIRES_MACOS` installs the test packages, and `macholib` for the check.

`tools/check_macos_wheel_bundles.py` takes the place of the fresh machine: it reads the load commands of every Mach-O file in the installed `bertini2` distribution (`_pybertini`, the CLI binary, the bundled `.dylibs`) and fails on any linked library that is not macOS's own (`/usr/lib/`, `/System/`) and does not resolve, through `@loader_path` or the file's `LC_RPATH` entries, to a file inside the distribution; it names each file and library.  It reads Mach-O with `macholib`, so it also runs on Linux against an unpacked wheel: on a wheel from `develop` (2026-12-22) it passed all 21 Mach-O files, and with `libgmp.10.dylib` removed it failed, naming the four files that link it.

`test_wheels_linux_macos` and `set_matrix`'s `macos_wheels` output, which only that job read, are removed; this amends ADR-0081's list of `set_matrix` outputs.

## Consequences

- A merge asks for six macOS runners instead of eleven, a pull request for two instead of three.  Each macOS wheel job takes about as long as its tests (well under a minute) longer.
- A wheel that failed its tests is never uploaded as an artifact: cibuildwheel fails before the upload step.
- Do not drop the bundle check from the macOS test command: on the build runner it is the only thing standing between an unbundled library and users.  Do not "fix" a failing check by adding a path to its accepted prefixes; bundle the library.
- Do not move the macOS tests back into a separate job to get a fresh machine without a reason that outweighs the runner cost; if a clean-machine install is ever needed, one job at one Python version would do.
- `open-mpi` belongs in `CIBW_BEFORE_TEST_MACOS`, not in a step before cibuildwheel: installed before the build, Homebrew could change the libraries the wheel bundles.
- ADR-0005's lesson (filter a matrix with `exclude`, not a job-level `if` on `matrix.os`) stands; the job it used as its example is gone.
